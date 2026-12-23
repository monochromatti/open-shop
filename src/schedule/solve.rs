//! Full-grid unit commitment and dispatch for a planning session.
//!
//! The discrete controls `z` (unit states, gate positions, river states) and
//! the continuous dispatch `x` are found by alternating two models:
//!
//! ```text
//! 1. warm start     reconstruct saved controls and improve them locally
//! 2. initial plan   dispatch full-grid controls when the gates are determined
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
//! The initial relaxation bounds its own grid. Later local models do not.
//! Each step is recorded with its elapsed time in a `SolveReport`.

use crate::optimization::bound::{Candidate, Purpose};
use crate::{
    Controls, Error, PreparedProblem, Schedule, ScheduleTime, SolveOptions, SolverStatus,
    deadline::Deadline,
    optimization::proposal::{self, DiscreteControls, Proposal},
};
use std::{
    collections::VecDeque,
    time::{Duration, Instant},
};

/// A schedule from an ordinary solve with the steps that produced it.
/// Times start after case preparation and include a warm-start replay.
#[derive(Clone, Debug)]
pub struct SolveReport {
    pub schedule: Schedule,
    /// When a schedule first passed reconstruction and finer replay.
    /// Absent if no step produced a verified schedule.
    pub first_verified: Option<Duration>,
    pub elapsed: Duration,
    /// Steps in the order they finished.
    pub events: Vec<SearchEvent>,
}

/// One finished step of the ordinary search.
#[derive(Clone, Debug)]
pub struct SearchEvent {
    /// Wall time from the start of the solve to the end of this step.
    pub elapsed: Duration,
    pub step: SearchStep,
}

/// A step of the ordinary search. `None` means the step returned no schedule.
#[derive(Clone, Debug)]
pub enum SearchStep {
    /// Saved controls reconstructed with the current inputs.
    WarmStart(Option<Trial>),
    /// Water plan from the affine river master.
    InitialPlan(Option<Trial>),
    /// One SCIP solve of the full-grid relaxation or a local proposal.
    Proposal {
        allowance: Duration,
        solve_time: Duration,
        /// SCIP termination status.
        termination: String,
        /// Solutions in SCIP's pool.
        solutions: usize,
        /// Distinct discrete assignments taken for dispatch.
        assignments: usize,
        /// Model revenue of the best SCIP solution, in the objective's
        /// currency; not a bound on the nonlinear objective.
        estimate: Option<f64>,
        /// SCIP's dual bound on the proposal objective.
        dual_bound: Option<f64>,
    },
    /// Nonlinear dispatch of one proposed assignment.
    Dispatch(Option<Trial>),
    /// Final dispatch from the result's own controls.
    Refinement(Option<Trial>),
}

/// The schedule returned by one step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Trial {
    /// Feasible after reconstruction, and finer replay converged.
    pub verified: bool,
    pub objective: f64,
    pub iterations: usize,
    pub solver_status: Option<SolverStatus>,
}

impl Trial {
    fn of(schedule: &Schedule) -> Self {
        Self {
            verified: schedule.validation.feasible
                && schedule.time_error.as_ref().is_some_and(|e| e.converged()),
            objective: schedule.objective,
            iterations: schedule.iterations,
            solver_status: schedule.solver_status,
        }
    }
}

/// Events recorded while solving.
struct Trace {
    started: Instant,
    events: Vec<SearchEvent>,
    first_verified: Option<Duration>,
}

impl Trace {
    fn record(&mut self, step: SearchStep) {
        let elapsed = self.started.elapsed();
        if let SearchStep::WarmStart(Some(trial))
        | SearchStep::InitialPlan(Some(trial))
        | SearchStep::Dispatch(Some(trial))
        | SearchStep::Refinement(Some(trial)) = &step
            && trial.verified
        {
            self.first_verified.get_or_insert(elapsed);
        }
        self.events.push(SearchEvent { elapsed, step });
    }
}

// Shares of the solve allowance `T`.
/// Warm start and initial plan finish by `T / 2`.
const INITIALIZATION_SHARE: f64 = 0.5;
/// Reserve one quarter for dispatch. Later local proposals and their
/// dispatch trials each use at most this share.
const STEP_SHARE: f64 = 0.25;
/// SQP iteration limit of one dispatch inside the search.
const DISPATCH_ITERATIONS: i32 = 200;
/// Proposals taken from one SCIP solution pool before any dispatch is
/// feasible; afterwards one per MILP.
const FIRST_PROPOSALS: usize = 4;

/// The state of an exhausted discrete search.
struct Search {
    best: Option<Schedule>,
    last: Option<Schedule>,
    dispatch_error: Option<Error>,
    /// Dispatch has already optimized from the incumbent’s physical controls.
    refined: bool,
}

impl PreparedProblem<'_> {
    pub(crate) fn solve_schedule(
        &self,
        options: &SolveOptions,
        initial: Option<&Controls>,
        initial_mesh: Option<(&ScheduleTime, usize)>,
    ) -> Result<SolveReport, Error> {
        options.validate()?;
        let mut trace = Trace {
            started: Instant::now(),
            events: Vec::new(),
            first_verified: None,
        };
        let schedule = self.search_schedule(options, initial, initial_mesh, &mut trace)?;
        Ok(SolveReport {
            schedule,
            first_verified: trace.first_verified,
            elapsed: trace.started.elapsed(),
            events: trace.events,
        })
    }

    fn search_schedule(
        &self,
        options: &SolveOptions,
        initial: Option<&Controls>,
        initial_mesh: Option<(&ScheduleTime, usize)>,
        trace: &mut Trace,
    ) -> Result<Schedule, Error> {
        let started = trace.started;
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
        if initial.is_some() {
            trace.record(SearchStep::WarmStart(reference.as_ref().map(Trial::of)));
        }
        let best = if reference.as_ref().is_some_and(|s| s.validation.feasible) {
            reference.take()
        } else if initial.is_none() && self.can_plan_water() {
            let plan = self
                .water_incumbent(options, started, &mut super::BoundedTimings::default())
                .map(|(_, schedule)| schedule);
            trace.record(SearchStep::InitialPlan(plan.as_ref().map(Trial::of)));
            plan
        } else {
            None
        };

        let search = self.search(best, reference.as_ref(), options, trace, deadline)?;
        // An infeasible linearization does not prove nonlinear infeasibility.
        // If every discrete control is prescribed, solve those equations directly.
        if search.best.is_none()
            && search.last.is_none()
            && let Some(controls) = self.prescribed_controls()
        {
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            if budget.time_limit > 0. {
                let result = self.dispatch(controls, None, &budget, deadline);
                trace.record(SearchStep::Dispatch(result.as_ref().ok().map(Trial::of)));
                return result;
            }
        }
        let result = search.best.or(search.last).or(reference).ok_or_else(|| {
            search
                .dispatch_error
                .unwrap_or_else(|| Error::NoSolution("no nonlinear dispatch point found".into()))
        })?;
        if search.refined {
            return Ok(result);
        }
        self.refine_final(result, options, trace, deadline)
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

    /// Without a reference trajectory, start from the case-wide power
    /// envelopes. The relaxation supplies controls only when withdrawals
    /// determine gate positions. Leave one dispatch allowance for replay.
    fn initial_dispatch(
        &self,
        known: Option<&Schedule>,
        options: &SolveOptions,
        trace: &mut Trace,
        deadline: Deadline,
    ) -> Result<Option<(Schedule, bool)>, Error> {
        let seconds = deadline.remaining();
        if seconds <= 0. {
            return Ok(None);
        }
        // The search values every plan here, on another thread.
        let shared = std::sync::Mutex::new((trace, None::<(Schedule, bool)>));
        let dispatch = |candidate: &Candidate, purpose: Purpose| -> Option<f64> {
            let mut budget = options.clone();
            budget.time_limit = deadline.remaining();
            if budget.time_limit <= 0.01 {
                return None;
            }
            let mut value: Option<f64> = None;
            let mut consider = |plan: &Schedule| {
                let trial = Trial::of(plan);
                let (trace, best) = &mut *shared.lock().unwrap();
                if trial.verified {
                    value = Some(value.map_or(plan.objective, |v| v.max(plan.objective)));
                    if best
                        .as_ref()
                        .is_none_or(|(s, _)| plan.objective >= s.objective)
                    {
                        *best = Some((plan.clone(), purpose == Purpose::Optimize));
                    }
                }
                trace.record(SearchStep::Dispatch(Some(trial)));
            };
            let result = self.refine_until(
                &candidate.controls,
                Some(&candidate.plan),
                &budget,
                &mut |plan| {
                    consider(plan);
                    purpose == Purpose::Secure && plan.validation.feasible
                },
            );
            if let Ok(plan) = result {
                consider(&plan);
            }
            value
        };
        match self.solve_relaxation(
            known.map_or(crate::optimization::bound::Search::Cold, |plan| {
                crate::optimization::bound::Search::Improve(plan, crate::BoundScope::Case)
            }),
            Duration::from_secs_f64(seconds),
            1e-3,
            &dispatch,
        ) {
            Ok(_) => {}
            Err(e) if e.failed_attempt() => {}
            Err(e) => return Err(e),
        }
        Ok(shared.into_inner().unwrap().1)
    }

    /// Alternate MILP proposals and nonlinear dispatch until a verified
    /// dispatch brings no gain, proposals repeat or time runs out.
    fn search(
        &self,
        mut best: Option<Schedule>,
        reference: Option<&Schedule>,
        options: &SolveOptions,
        trace: &mut Trace,
        deadline: Deadline,
    ) -> Result<Search, Error> {
        let started = trace.started;
        let mut excluded = Vec::new();
        let mut proposals = VecDeque::new();
        let mut dispatched = Vec::new();
        let mut last = None;
        let mut dispatch_error = None;
        let mut refined = false;
        if let Some((plan, optimized)) =
            self.initial_dispatch(best.as_ref(), options, trace, deadline)?
            && best.as_ref().is_none_or(|b| plan.objective > b.objective)
        {
            dispatched.push(Proposal::from_schedule(self, &plan)?.controls);
            best = Some(plan);
            refined = optimized;
        }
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
                    Ok((proposals, step)) => {
                        trace.record(step);
                        proposals.into()
                    }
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
                Ok(result) => {
                    trace.record(SearchStep::Dispatch(Some(Trial::of(&result))));
                    result
                }
                Err(error) if error.failed_attempt() => {
                    trace.record(SearchStep::Dispatch(None));
                    dispatch_error = Some(error);
                    excluded.push(proposal.controls);
                    continue;
                }
                Err(error) => return Err(error),
            };
            if result.validation.feasible {
                // When the proposed discrete decisions match the saved plan,
                // dispatch already started from that plan's physical controls.
                // Repeating the same refinement would consume the final budget.
                let from_incumbent = best.is_some() && physical_start.is_some();
                if best
                    .as_ref()
                    .is_some_and(|s| result.objective <= s.objective)
                {
                    refined |= from_incumbent;
                    break;
                }
                refined = from_incumbent;
                best = Some(result.clone());
                proposals.clear();
            } else {
                // This excludes a failed local trial only from this proposal
                // search; it is not a proof that the assignment is infeasible.
                excluded.push(proposal.controls.clone());
            }
            last = Some(result);
        }
        Ok(Search {
            best,
            last,
            dispatch_error,
            refined,
        })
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
        trace: &mut Trace,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let remaining = options.time_limit - trace.started.elapsed().as_secs_f64();
        if remaining <= 0.01 {
            return Ok(result);
        }
        let start = Proposal::from_schedule(self, &result)?;
        let mut budget = options.clone();
        budget.time_limit = remaining;
        let refined = self.dispatch(start.controls.clone(), Some(&start), &budget, deadline);
        trace.record(SearchStep::Refinement(refined.as_ref().ok().map(Trial::of)));
        let refined = match refined {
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
