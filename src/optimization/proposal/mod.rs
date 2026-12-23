//! Unit and gate proposals with linearized hydraulics and exact water balance.
//! These schedules initialize nonlinear dispatch; their objectives are not bounds
//! on the nonlinear problem. No-good cuts let search change earlier unit and gate decisions.

mod model;

/// Relative gap for selecting a discrete assignment before hydraulic replay.
pub(crate) const COMMITMENT_GAP: f64 = 0.01;

use crate::{Error, Schedule, numerics::time_grid::TimeDiscretization};
use model::{OBJECTIVE_SCALE, ProposalModel, Reference};
use oximo::{ScipOptions, ScipPersistent, prelude::*};
use std::time::Duration;

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct DiscreteControls {
    pub unit_on: Vec<Vec<bool>>,
    pub gate_position: Vec<Vec<usize>>,
    /// Only reaches with a positive on-state minimum, in prepared domain order.
    pub river_on: Vec<Vec<bool>>,
}
#[derive(Clone)]
pub(crate) struct Proposal {
    pub grid: Vec<f64>,
    pub time: crate::ScheduleTime,
    pub transport_substeps: usize,
    pub controls: DiscreteControls,
    pub storage: Vec<Vec<f64>>,
    pub flow: Vec<Vec<f64>>,
    pub tunnel_flow: Vec<Vec<f64>>,
    pub river_withdrawal: Vec<Vec<f64>>,
    pub river_opening: Vec<Vec<f64>>,
    pub head: Vec<Vec<f64>>,
    pub reserve_capacity: Option<crate::ReserveCapacity>,
}

impl Proposal {
    /// Bounded physical control guesses for reconstruction. This initializes a
    /// nonlinear solve; acceptance still checks the original physical limits.
    pub fn physical_controls(
        &self,
        p: &crate::PreparedProblem<'_>,
    ) -> Result<crate::Controls, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let target = TimeDiscretization::new(&p.case().grid, &self.grid)?;
        let mesh = |grid: &[f64]| TimeDiscretization::new(&p.case().grid, grid);
        let flow = self
            .flow
            .iter()
            .enumerate()
            .map(|(g, row)| mesh(self.time.unit_flow(g))?.mean_row(row, 0.))
            .collect::<Result<Vec<_>, _>>()?;
        let opening = self
            .river_opening
            .iter()
            .enumerate()
            .map(|(e, row)| mesh(self.time.river_withdrawal(e))?.mean_row(row, 0.))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(crate::Controls {
            reserve_capacity: self.reserve_capacity.clone(),
            head_guess: Some(crate::HeadGuess {
                grid: self.grid.clone(),
                head: self
                    .head
                    .iter()
                    .enumerate()
                    .map(|(n, row)| mesh(self.time.node(n))?.project_rates(row, &target))
                    .collect::<Result<Vec<_>, _>>()?,
            }),
            commitment: self.controls.unit_on.clone(),
            unit_flow: flow
                .iter()
                .enumerate()
                .map(|(g, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, &q)| {
                            if self.controls.unit_on[g][t] {
                                let limits = p.data.operating.units[g][t].flow;
                                q.clamp(limits.min, limits.max)
                            } else {
                                0.
                            }
                        })
                        .collect()
                })
                .collect(),
            river_opening: opening
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, &a)| {
                            let limits = p.data.operating.river_gate[e][t];
                            a.clamp(limits.min, limits.max)
                        })
                        .collect()
                })
                .collect(),
            tunnel_opening: p
                .data
                .operating
                .tunnels
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, interval)| {
                            interval.positions[self.controls.gate_position[e][t]].opening
                        })
                        .collect()
                })
                .collect(),
        })
    }
    pub fn from_schedule(
        problem: &crate::PreparedProblem<'_>,
        result: &Schedule,
    ) -> Result<Self, Error> {
        let physical_controls = result.controls()?;
        let release = result
            .river_release
            .iter()
            .enumerate()
            .map(|(e, row)| {
                crate::numerics::time_grid::TimeDiscretization::new(
                    &problem.case().grid,
                    result.time.river_arrival(e),
                )?
                .mean_row(row, 0.)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let gate_position = problem
            .data
            .operating
            .tunnels
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, v)| v.position_of(physical_controls.tunnel_opening[e][t]))
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| Error::Model("result contains an undeclared tunnel opening".into()))?;
        Ok(Self {
            controls: DiscreteControls {
                unit_on: physical_controls.commitment,
                gate_position,
                river_on: problem
                    .observations
                    .domains
                    .iter()
                    .map(|d| {
                        release[d.river]
                            .iter()
                            .map(|&q| problem.case().system.rivers[d.river].flow_on(q))
                            .collect()
                    })
                    .collect(),
            },
            grid: result.grid.clone(),
            time: result.time.clone(),
            transport_substeps: result.transport_substeps,
            storage: result.storage.clone(),
            flow: result.unit_flow.clone(),
            tunnel_flow: result.tunnel_flow.clone(),
            river_withdrawal: result.river_withdrawal.clone(),
            river_opening: result.river_opening.clone(),
            head: result.head.clone(),
            reserve_capacity: physical_controls.reserve_capacity,
        })
    }
    /// Transfer a starting trajectory onto the desired time partitions.
    /// Rate projection preserves volume and state interpolation retains common vertices.
    pub fn on_grid(&self, grid: &[f64]) -> Result<std::borrow::Cow<'_, Self>, Error> {
        use std::borrow::Cow;
        if self.grid == grid && self.time.common(grid) {
            return Ok(Cow::Borrowed(self));
        }
        Ok(Cow::Owned(
            self.on_time(grid, &self.time.on_common_grid(grid))?,
        ))
    }
    pub fn on_time(&self, grid: &[f64], time: &crate::ScheduleTime) -> Result<Self, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let mesh = |g: &[f64]| TimeDiscretization::new(g, g);
        let project = |row: &[f64], source: &[f64], target: &[f64]| {
            mesh(source)?.project_rates(row, &mesh(target)?)
        };
        Ok(Self {
            grid: grid.to_vec(),
            time: time.clone(),
            transport_substeps: self.transport_substeps,
            controls: self.controls.clone(),
            storage: self
                .storage
                .iter()
                .enumerate()
                .map(|(r, row)| mesh(self.time.node(r))?.project_states(row, &mesh(time.node(r))?))
                .collect::<Result<Vec<_>, _>>()?,
            flow: self
                .flow
                .iter()
                .enumerate()
                .map(|(g, row)| project(row, self.time.unit_flow(g), time.unit_flow(g)))
                .collect::<Result<Vec<_>, _>>()?,
            tunnel_flow: self
                .tunnel_flow
                .iter()
                .enumerate()
                .map(|(e, row)| project(row, self.time.tunnel(e), time.tunnel(e)))
                .collect::<Result<Vec<_>, _>>()?,
            river_withdrawal: self
                .river_withdrawal
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    project(row, self.time.river_withdrawal(e), time.river_withdrawal(e))
                })
                .collect::<Result<Vec<_>, _>>()?,
            river_opening: self
                .river_opening
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    project(row, self.time.river_withdrawal(e), time.river_withdrawal(e))
                })
                .collect::<Result<Vec<_>, _>>()?,
            head: self
                .head
                .iter()
                .enumerate()
                .map(|(n, row)| project(row, self.time.node(n), time.node(n)))
                .collect::<Result<Vec<_>, _>>()?,
            reserve_capacity: self.reserve_capacity.clone(),
        })
    }
}

/// Solve the proposal model and return up to `maximum` distinct discrete
/// assignments from SCIP's solution pool, best first. `excluded` assignments
/// are cut off. `previous` is the linearization reference, and its discrete
/// controls are offered to SCIP as a starting solution. With `refining`,
/// the reference already came from a dispatched proposal, so SCIP stops at
/// a quarter of the allowance once it has any solution. Also returns the
/// SCIP outcome as a search step.
pub(crate) fn propose(
    problem: &crate::PreparedProblem<'_>,
    previous: Option<&Schedule>,
    excluded: &[DiscreteControls],
    seconds: f64,
    maximum: usize,
    refining: bool,
) -> Result<(Vec<Proposal>, crate::SearchStep), Error> {
    let case = problem.case();
    let seed_commitment = previous.is_none()
        && excluded.is_empty()
        && case
            .system
            .units
            .iter()
            .any(|unit| unit.operation.initial_on);
    let reference = Reference {
        power: previous
            .map(|s| {
                s.unit_power
                    .iter()
                    .enumerate()
                    .map(|(g, row)| {
                        TimeDiscretization::new(&case.grid, s.time.unit_power(g))?.mean_row(row, 0.)
                    })
                    .collect::<Result<Vec<_>, _>>()
            })
            .transpose()?,
        point: previous
            .map(|s| {
                Proposal::from_schedule(problem, s)?
                    .on_grid(&case.grid)
                    .map(|p| p.into_owned())
            })
            .transpose()?,
    };
    let m = Model::new("unit commitment");
    let model = ProposalModel::build(problem, &m, &reference, excluded, seed_commitment)?;

    // A small gap suffices for the approximate proposal objective. The
    // independent objective bound uses its own solver settings.
    let options = ScipOptions::default()
        .mip_gap(COMMITMENT_GAP)
        .time_limit(Duration::from_secs_f64(seconds))
        .threads(1)
        .real_param("heuristics/completesol/maxunknownrate", 1.0)
        .verbose(false);
    // A started solution lets SCIP stop early. A first proposal from an
    // unrelated reference keeps the full allowance to find a different one.
    let options = if seed_commitment || refining {
        options.real_param("limits/softtime", seconds / 4.)
    } else {
        options
    };
    let result = ScipPersistent::new()
        .solve(&m, &options)
        .map_err(|e| Error::Solver(e.to_string()))?;

    let mut proposals: Vec<Proposal> = Vec::new();
    for point in &result.solutions {
        let value = |variable| {
            point
                .value_of(variable)
                .map_err(|e| Error::Solver(e.to_string()))?
                .ok_or_else(|| Error::Solver("SCIP returned an incomplete solution".into()))
        };
        let controls = model.controls(problem, value)?;
        if proposals.iter().any(|p| p.controls == controls) {
            continue;
        }
        proposals.push(model.proposal(
            problem,
            reference.point.as_ref(),
            controls,
            value,
            |id| point.value(id).unwrap_or(f64::NAN),
        )?);
        if proposals.len() == maximum {
            break;
        }
    }
    let step = summary(
        &result,
        Duration::from_secs_f64(seconds),
        proposals.len(),
        OBJECTIVE_SCALE,
    );
    Ok((proposals, step))
}

/// Report SCIP quantities in the same currency for both proposal models.
pub(crate) fn summary(
    result: &SolverResult,
    allowance: Duration,
    assignments: usize,
    scale: f64,
) -> crate::SearchStep {
    crate::SearchStep::Proposal {
        allowance,
        solve_time: result.solve_time,
        termination: format!("{:?}", result.termination),
        solutions: result.solutions.len(),
        assignments,
        estimate: result.objective().map(|v| v * scale),
        dual_bound: result.best_bound.map(|v| v * scale),
    }
}
