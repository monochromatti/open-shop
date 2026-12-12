//! Full-grid unit commitment and dispatch for a planning session.

use crate::{
    Error, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    optimization::commitment::{self, DiscreteControls, Proposal},
};
use std::{collections::VecDeque, time::Instant};

impl PreparedProblem<'_> {
    pub(crate) fn solve_schedule(
        &self,
        options: &SolveOptions,
        initial: Option<&crate::Controls>,
        initial_mesh: Option<(&crate::ScheduleTime, usize)>,
    ) -> Result<Schedule, Error> {
        options.validate()?;
        let started = Instant::now();
        let deadline = Deadline::after(started, options.time_limit);
        let mut reference = match (initial, initial_mesh) {
            (Some(controls), Some((grid, transport_substeps))) => {
                match self
                    .on_time_before(grid, transport_substeps, deadline)
                    .and_then(|problem| problem.reconstruct_before(controls, deadline))
                {
                    Ok(schedule) => Some(schedule),
                    // Forecast and operating changes can invalidate a warm start.
                    Err(Error::Input(_) | Error::Solver(_) | Error::HydraulicStep { .. }) => None,
                    Err(error) => return Err(error),
                }
            }
            (Some(controls), None) => Some(match self.reconstruct_before(controls, deadline) {
                Ok(s) => s,
                Err(Error::HydraulicStep { .. }) => {
                    self.reconstruct_refining(
                        controls,
                        self.layout
                            .schedule_time(&self.data.topology)
                            .component_grids(),
                        self.routing.transport_substeps,
                        deadline,
                    )?
                    .1
                }
                Err(error) => return Err(error),
            }),
            (None, _) => None,
        };
        // Verification and projected improvements share one allowance.
        // Keep the second half for commitment and nonlinear dispatch.
        let initialization_deadline = Deadline::after(started, options.time_limit * 0.5);
        if let (Some(schedule), Some(controls)) = (reference.take(), initial) {
            reference = Some(self.resolve_controls(
                schedule,
                controls,
                &options.time_accuracy,
                initialization_deadline,
            )?);
        }
        let mut best = if reference.as_ref().is_some_and(|s| s.validation.feasible) {
            reference.take()
        } else if initial.is_none() {
            self.continue_releases(options, initialization_deadline)
        } else {
            None
        };
        if self.routing.has_dispersion
            && let Some(s) = &best
            && let Some(trial) = self.drawdown(s, options, initialization_deadline)
        {
            best = Some(trial);
        }
        let mut excluded = Vec::new();
        let mut proposals = VecDeque::new();
        let mut dispatched = Vec::new();
        let mut last = None;
        let mut dispatch_error = None;
        let mut improved_commitment = false;
        while options.time_limit - started.elapsed().as_secs_f64() > 0.01 {
            let remaining = options.time_limit - started.elapsed().as_secs_f64();
            if proposals.is_empty() {
                // Before the first feasible dispatch, try assignments already
                // found by SCIP before spending time on another MILP.
                let maximum = if best.is_none() { 4 } else { 1 };
                proposals = match commitment::propose(
                    self,
                    best.as_ref().or(reference.as_ref()),
                    &excluded,
                    remaining.min(options.time_limit / 4.),
                    maximum,
                ) {
                    Ok(proposals) => proposals.into(),
                    Err(Error::Solver(_) | Error::HydraulicStep { .. }) if best.is_some() => break,
                    Err(error) => return Err(error),
                };
            }
            let Some(mut proposal) = proposals.pop_front() else {
                break;
            };
            // Re-solving an unchanged integer assignment adds no new search
            // direction. Use the remaining allowance to refine its dispatch.
            if dispatched.contains(&proposal.controls) {
                break;
            }
            dispatched.push(proposal.controls.clone());
            let mut budget = options.clone();
            budget.time_limit =
                (options.time_limit - started.elapsed().as_secs_f64()).min(options.time_limit / 4.);
            if budget.time_limit <= 0. {
                break;
            }
            budget.max_iterations = options.max_iterations.min(200);
            if let Some(previous) = best.as_ref().or(last.as_ref()).or(reference.as_ref())
                && (proposal.grid != previous.grid
                    || proposal.transport_substeps != previous.transport_substeps)
            {
                // Retain the hydraulic resolution across changes in commitment.
                // The proposed flows still initialize each nonlinear dispatch.
                proposal = proposal.on_time(&previous.grid, &previous.time)?;
                proposal.transport_substeps = previous.transport_substeps;
            }
            let physical_start = if dispatched.len() == 1 {
                best.as_ref()
                    .or(reference.as_ref())
                    .map(|s| Proposal::from_schedule(self, s))
                    .transpose()?
                    .filter(|p| p.controls == proposal.controls)
            } else {
                None
            };
            let result = match self.dispatch(
                proposal.controls.clone(),
                physical_start.as_ref().or(Some(&proposal)),
                &budget,
                deadline,
            ) {
                Ok(result) => result,
                Err(error @ Error::Solver(_)) => {
                    dispatch_error = Some(error);
                    excluded.push(proposal.controls);
                    continue;
                }
                Err(error) => return Err(error),
            };
            if result.validation.feasible {
                if let Some(incumbent) = best {
                    if result.objective <= incumbent.objective {
                        return Ok(incumbent);
                    }
                    improved_commitment = true;
                }
                best = Some(result.clone());
                proposals.clear();
            } else {
                // This excludes a failed local trial only from this proposal
                // search; it is not a proof that the assignment is infeasible.
                excluded.push(proposal.controls.clone());
            }
            last = Some(result);
        }
        // An infeasible linearization does not prove nonlinear infeasibility.
        // If every discrete control is prescribed, solve those equations directly.
        if best.is_none() && last.is_none() {
            let unit_on = self
                .case()
                .system
                .units
                .iter()
                .enumerate()
                .map(|(g, u)| {
                    self.data.operating.units[g]
                        .iter()
                        .enumerate()
                        .map(|(t, interval)| {
                            self.case()
                                .commitment
                                .get(&u.name)
                                .map(|on| on[t])
                                .or(interval.forced)
                        })
                        .collect::<Option<Vec<_>>>()
                })
                .collect::<Option<Vec<_>>>();
            let gate_position = self
                .data
                .operating
                .tunnels
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|interval| (interval.positions.len() == 1).then_some(0))
                        .collect::<Option<Vec<_>>>()
                })
                .collect::<Option<Vec<_>>>();
            if let (Some(unit_on), Some(gate_position)) = (unit_on, gate_position)
                && self.observations.domains.is_empty()
            {
                let mut budget = options.clone();
                budget.time_limit -= started.elapsed().as_secs_f64();
                if budget.time_limit > 0. {
                    return self.dispatch(
                        DiscreteControls {
                            unit_on,
                            gate_position,
                            river_on: vec![],
                        },
                        None,
                        &budget,
                        deadline,
                    );
                }
            }
        }
        let result = best.or(last).or(reference).ok_or_else(|| {
            dispatch_error.unwrap_or_else(|| {
                Error::Solver("no nonlinear dispatch point found within the time allowance".into())
            })
        })?;
        // A search that has improved an independently verified schedule
        // returns that schedule when the discrete search ends. Reserve the
        // final continuous refinement for a lone feasible assignment.
        if improved_commitment {
            return Ok(result);
        }
        let remaining = options.time_limit - started.elapsed().as_secs_f64();
        if remaining > 0.01 {
            let start = Proposal::from_schedule(self, &result)?;
            let mut budget = options.clone();
            budget.time_limit = remaining;
            let refined =
                match self.dispatch(start.controls.clone(), Some(&start), &budget, deadline) {
                    Ok(refined) => refined,
                    Err(Error::Solver(_) | Error::HydraulicStep { .. })
                        if result.validation.feasible =>
                    {
                        return Ok(result);
                    }
                    Err(error) => return Err(error),
                };
            if refined.validation.feasible
                && (!result.validation.feasible || refined.objective >= result.objective)
            {
                return Ok(refined);
            }
        }
        Ok(result)
    }
}
