//! Full-grid unit commitment and dispatch for a planning session.
//!
//! ```text
//! 1. warm start     reconstruct saved controls and improve them locally
//! 2. initial plan   dispatch a water plan when withdrawals fix the gates
//! 3. search         branch and bound over unit, gate and river decisions,
//!                   each complete plan valued by nonlinear dispatch
//! 4. refine         finish the dispatch of a plan found only in passing
//! ```
//!
//! Every returned schedule passes independent reconstruction and replay.
//! The search is that of `optimization::bound`, on the operating grid.
//! Each step is recorded with its elapsed time in a `SolveReport`.

use crate::optimization::bound::{Candidate, Purpose};
use crate::{
    Controls, Error, PreparedProblem, Schedule, ScheduleTime, SolveOptions, SolverStatus,
    deadline::Deadline,
    optimization::start::{DiscreteControls, StartingPoint},
};
use std::time::{Duration, Instant};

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
    /// Nonlinear dispatch of one plan of the search.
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

/// Warm start and initial plan finish by this share of the allowance.
const INITIALIZATION_SHARE: f64 = 0.5;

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
        let mut best = if reference.as_ref().is_some_and(|s| s.validation.feasible) {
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

        let mut optimized = false;
        if let Some((plan, complete)) =
            self.search_plans_adaptively(best.as_ref(), options, trace, deadline)?
            && best.as_ref().is_none_or(|b| plan.objective > b.objective)
        {
            best = Some(plan);
            optimized = complete;
        }
        // With every decision prescribed there is nothing to search. Dispatch
        // solves the equations directly, whatever the relaxation concluded.
        if best.is_none()
            && let Some(controls) = self.prescribed_controls()
            && deadline.remaining() > 0.
        {
            let mut budget = options.clone();
            budget.time_limit = deadline.remaining();
            let result = self.dispatch(controls, None, &budget, deadline);
            trace.record(SearchStep::Dispatch(result.as_ref().ok().map(Trial::of)));
            return result;
        }
        let result = best
            .or(reference)
            .ok_or_else(|| Error::NoSolution("no nonlinear dispatch point found".into()))?;
        if optimized {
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

    /// Search the plans of the case, each dispatched on its own adaptive time
    /// steps. Returns the best verified schedule and whether its dispatch ran
    /// to optimality. `known` sets the value to exceed.
    fn search_plans_adaptively(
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
        let start = StartingPoint::from_schedule(self, &result)?;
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
