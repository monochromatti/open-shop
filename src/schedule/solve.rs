//! Full-grid unit commitment and dispatch for a planning session.
//!
//! The discrete controls `z` (unit states, gate positions, river states) and
//! the continuous dispatch `x` are found by alternating two models:
//!
//! ```text
//! 1. warm start     reconstruct saved controls and improve them locally
//! 2. initial plan   a verified water plan from the affine river master
//! 3. search         repeat
//!                     z ← next MILP proposal, cutting off excluded assignments
//!                     x ← nonlinear dispatch with z fixed
//!                     better verified x → incumbent; no gain → stop;
//!                     failed x → exclude z
//!                   until a proposal repeats or time runs out
//! 4. refine         one more dispatch from the result's own controls
//! ```
//!
//! Every returned schedule passes independent reconstruction and replay.
//! Neither model gives a bound; see `optimization::bound` for that.

use crate::{
    Controls, Error, PreparedProblem, Schedule, ScheduleTime, SolveOptions,
    deadline::Deadline,
    optimization::proposal::{self, DiscreteControls, Proposal},
};
use std::{collections::VecDeque, time::Instant};

// Shares of the solve allowance `T`.
/// Warm start and initial plan finish by `T / 2`.
const INITIALIZATION_SHARE: f64 = 0.5;
/// Each proposal MILP and each nonlinear dispatch gets at most `T / 4`.
const STEP_SHARE: f64 = 0.25;
/// SQP iteration limit of one dispatch inside the search.
const DISPATCH_ITERATIONS: i32 = 200;
/// Proposals taken from one SCIP solution pool before any dispatch is
/// feasible; afterwards one per MILP.
const FIRST_PROPOSALS: usize = 4;

/// How the discrete search ended. Returned once per solve, so size is irrelevant.
#[allow(clippy::large_enum_variant)]
enum SearchEnd {
    /// A verified dispatch did not improve this incumbent.
    NoGain(Schedule),
    /// Proposals repeated, failed or ran out of time.
    Exhausted(Search),
}

/// The state of an exhausted discrete search.
struct Search {
    best: Option<Schedule>,
    last: Option<Schedule>,
    dispatch_error: Option<Error>,
    /// An accepted proposal improved on an earlier verified schedule.
    improved_commitment: bool,
}

impl PreparedProblem<'_> {
    pub(crate) fn solve_schedule(
        &self,
        options: &SolveOptions,
        initial: Option<&Controls>,
        initial_mesh: Option<(&ScheduleTime, usize)>,
    ) -> Result<Schedule, Error> {
        options.validate()?;
        let started = Instant::now();
        let deadline = Deadline::after(started, options.time_limit);
        let mut reference = self.warm_start(initial, initial_mesh, deadline)?;
        // Verification and projected improvements share one allowance.
        // Keep the second half for commitment and nonlinear dispatch.
        let initialization_deadline =
            Deadline::after(started, options.time_limit * INITIALIZATION_SHARE);
        if let (Some(schedule), Some(controls)) = (reference.take(), initial) {
            reference = Some(self.resolve_controls(
                schedule,
                controls,
                &options.time_accuracy,
                initialization_deadline,
            )?);
        }
        let best = if reference.as_ref().is_some_and(|s| s.validation.feasible) {
            reference.take()
        } else if initial.is_none() && self.can_plan_water() {
            self.water_incumbent(options, started, &mut super::BoundedTimings::default())
                .map(|(_, schedule)| schedule)
        } else {
            None
        };

        let search = match self.search(best, reference.as_ref(), options, started, deadline)? {
            SearchEnd::NoGain(incumbent) => return Ok(incumbent),
            SearchEnd::Exhausted(search) => search,
        };
        // An infeasible linearization does not prove nonlinear infeasibility.
        // If every discrete control is prescribed, solve those equations directly.
        if search.best.is_none()
            && search.last.is_none()
            && let Some(controls) = self.prescribed_controls()
        {
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            if budget.time_limit > 0. {
                return self.dispatch(controls, None, &budget, deadline);
            }
        }
        let result = search.best.or(search.last).or(reference).ok_or_else(|| {
            search
                .dispatch_error
                .unwrap_or_else(|| Error::NoSolution("no nonlinear dispatch point found".into()))
        })?;
        // A search that has improved an independently verified schedule
        // returns that schedule when the discrete search ends. Reserve the
        // final continuous refinement for a lone feasible assignment.
        if search.improved_commitment {
            return Ok(result);
        }
        self.refine_final(result, options, started, deadline)
    }

    /// Reconstruct saved controls, on their own time partitions when given.
    /// Forecast and operating changes can invalidate a warm start.
    fn warm_start(
        &self,
        initial: Option<&Controls>,
        initial_mesh: Option<(&ScheduleTime, usize)>,
        deadline: Deadline,
    ) -> Result<Option<Schedule>, Error> {
        let Some(controls) = initial else {
            return Ok(None);
        };
        if let Some((grid, transport_substeps)) = initial_mesh {
            return match self
                .on_time_before(grid, transport_substeps, deadline)
                .and_then(|problem| problem.reconstruct_before(controls, deadline))
            {
                Ok(schedule) => Ok(Some(schedule)),
                Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => Ok(None),
                Err(error) => Err(error),
            };
        }
        match self.reconstruct_before(controls, deadline) {
            Ok(schedule) => Ok(Some(schedule)),
            Err(Error::HydraulicStep { .. }) => {
                let grids = self
                    .layout
                    .schedule_time(&self.data.topology)
                    .component_grids();
                let refined = self.reconstruct_refining(
                    controls,
                    grids,
                    self.routing.transport_substeps,
                    deadline,
                )?;
                Ok(Some(refined.1))
            }
            Err(error) => Err(error),
        }
    }

    /// Alternate MILP proposals and nonlinear dispatch until a verified
    /// dispatch brings no gain, proposals repeat or time runs out.
    fn search(
        &self,
        mut best: Option<Schedule>,
        reference: Option<&Schedule>,
        options: &SolveOptions,
        started: Instant,
        deadline: Deadline,
    ) -> Result<SearchEnd, Error> {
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
                let maximum = if best.is_none() { FIRST_PROPOSALS } else { 1 };
                proposals = match proposal::propose(
                    self,
                    best.as_ref().or(reference),
                    &excluded,
                    remaining.min(options.time_limit * STEP_SHARE),
                    maximum,
                    !dispatched.is_empty(),
                ) {
                    Ok(proposals) => proposals.into(),
                    Err(error) if error.failed_replay() && best.is_some() => {
                        break;
                    }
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
            budget.time_limit = (options.time_limit - started.elapsed().as_secs_f64())
                .min(options.time_limit * STEP_SHARE);
            if budget.time_limit <= 0. {
                break;
            }
            budget.max_iterations = options.max_iterations.min(DISPATCH_ITERATIONS);
            if let Some(previous) = best.as_ref().or(last.as_ref()).or(reference)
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
                    .or(reference)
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
                Err(error) if error.failed_attempt() => {
                    dispatch_error = Some(error);
                    excluded.push(proposal.controls);
                    continue;
                }
                Err(error) => return Err(error),
            };
            if result.validation.feasible {
                if let Some(incumbent) = best {
                    if result.objective <= incumbent.objective {
                        return Ok(SearchEnd::NoGain(incumbent));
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
        Ok(SearchEnd::Exhausted(Search {
            best,
            last,
            dispatch_error,
            improved_commitment,
        }))
    }

    /// Discrete controls when the input fixes every one of them: unit states
    /// by commitment or forced intervals, single-position gates, and no river
    /// operating states.
    fn prescribed_controls(&self) -> Option<DiscreteControls> {
        if !self.observations.domains.is_empty() {
            return None;
        }
        let case = self.case();
        let unit_on = case
            .system
            .units
            .iter()
            .zip(&self.data.operating.units)
            .map(|(unit, intervals)| {
                intervals
                    .iter()
                    .enumerate()
                    .map(|(t, interval)| {
                        case.commitment
                            .get(&unit.name)
                            .map(|on| on[t])
                            .or(interval.forced)
                    })
                    .collect()
            })
            .collect::<Option<_>>()?;
        let gate_position = self
            .data
            .operating
            .tunnels
            .iter()
            .map(|row| {
                row.iter()
                    .map(|interval| (interval.positions.len() == 1).then_some(0))
                    .collect()
            })
            .collect::<Option<_>>()?;
        Some(DiscreteControls {
            unit_on,
            gate_position,
            river_on: vec![],
        })
    }

    /// Dispatch once more from the result's own controls with the remaining
    /// time. Keep the refinement only if it is verified and no worse.
    fn refine_final(
        &self,
        result: Schedule,
        options: &SolveOptions,
        started: Instant,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let remaining = options.time_limit - started.elapsed().as_secs_f64();
        if remaining <= 0.01 {
            return Ok(result);
        }
        let start = Proposal::from_schedule(self, &result)?;
        let mut budget = options.clone();
        budget.time_limit = remaining;
        let refined = match self.dispatch(start.controls.clone(), Some(&start), &budget, deadline) {
            Ok(refined) => refined,
            Err(error) if error.failed_replay() && result.validation.feasible => {
                return Ok(result);
            }
            Err(error) => return Err(error),
        };
        if refined.validation.feasible
            && (!result.validation.feasible || refined.objective >= result.objective)
        {
            return Ok(refined);
        }
        Ok(result)
    }
}
