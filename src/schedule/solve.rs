//! Full-grid unit commitment and dispatch for a planning session.
//!
//! ```text
//! 1. warm start     reconstruct saved controls and improve them locally
//! 2. search         branch and bound over unit, gate and river decisions,
//!                   each complete plan valued by nonlinear dispatch
//! 3. refine         dispatch the saved schedule again if none is better
//! ```
//!
//! Every returned schedule passes independent reconstruction and replay.
//! The search is that of `optimization::bound`, on the operating grid.
//! Each step is recorded with its elapsed time in a `SolveReport`.

use crate::optimization::bound::{Candidate, Relaxation, Search};
use crate::{
    BoundScope, Controls, Error, ObjectiveBound, PreparedProblem, Schedule, ScheduleTime,
    SolveOptions, SolverStatus, VerifiedSchedule,
    deadline::Deadline,
    optimization::start::{DiscreteControls, StartingPoint},
};
use std::time::{Duration, Instant};

/// Result of a solve: the best verified schedule, any upper bound on the time
/// steps of the case, and the timed search steps. Times start after case
/// preparation and include a warm-start replay.
#[derive(Clone, Debug)]
pub struct SolveReport {
    /// The best verified schedule. Absent if none was found, which does not
    /// establish infeasibility.
    pub schedule: Option<VerifiedSchedule>,
    /// Comparison of `schedule` with the upper bound, when both a verified
    /// schedule and a finite bound were found in time.
    pub bound: Option<ObjectiveBound>,
    /// Numerical upper bound on the income of every schedule on the time steps
    /// of the case, when a finite bound was found in time.
    pub upper_bound: Option<f64>,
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
    /// Nonlinear dispatch of one plan of the search.
    Dispatch(Option<Trial>),
    /// Final dispatch from the result's own controls.
    Refinement(Option<Trial>),
}

/// The schedule returned by one step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Trial {
    /// See [`Schedule::is_verified`].
    pub verified: bool,
    pub objective: f64,
    pub iterations: usize,
    pub solver_status: Option<SolverStatus>,
}

impl Trial {
    fn of(schedule: &Schedule) -> Self {
        Self {
            verified: schedule.is_verified(),
            objective: schedule.objective,
            iterations: schedule.iterations,
            solver_status: schedule.solver_status,
        }
    }
}

/// Events recorded while solving.
pub(super) struct Trace {
    pub started: Instant,
    pub events: Vec<SearchEvent>,
    pub first_verified: Option<Duration>,
}

impl Trace {
    pub(super) fn new(started: Instant) -> Self {
        Self {
            started,
            events: vec![],
            first_verified: None,
        }
    }

    fn record(&mut self, step: SearchStep) {
        let elapsed = self.started.elapsed();
        if let SearchStep::WarmStart(Some(trial))
        | SearchStep::Dispatch(Some(trial))
        | SearchStep::Refinement(Some(trial)) = &step
            && trial.verified
        {
            self.first_verified.get_or_insert(elapsed);
        }
        self.events.push(SearchEvent { elapsed, step });
    }
}

/// The warm start finishes by this share of the allowance.
const INITIALIZATION_SHARE: f64 = 0.5;

/// Controls to start from, with their time partitions if these are known.
pub(super) type Start<'s> = (&'s Controls, Option<&'s ScheduleTime>);

/// Result of a search: the best verified schedule, and an upper bound for the
/// time steps of the case or the reason why there is none.
pub(super) struct Found {
    pub schedule: Option<VerifiedSchedule>,
    pub relaxation: Result<Relaxation, Error>,
}

impl PreparedProblem<'_> {
    /// The one search behind every solve. Each plan is dispatched and verified
    /// on the time steps it needs, and the bound uses those of the case.
    pub(super) fn search_schedule(
        &self,
        options: &SolveOptions,
        start: Option<Start>,
        scope: BoundScope,
        max_relative_gap: f64,
        trace: &mut Trace,
    ) -> Result<Found, Error> {
        options.validate()?;
        let deadline = Deadline::after(trace.started, options.time_limit);
        let mut reference = None;
        let mut adapted = None;
        if let Some((controls, time)) = start {
            // Keep the second half of the time for commitment and dispatch.
            let half = Deadline::after(trace.started, options.time_limit * INITIALIZATION_SHARE);
            if let Some(mut projected) = controls.adapt(self) {
                let mut reconstructed = self.warm_start(&projected, time, half)?;
                if reconstructed.is_none()
                    && (time.is_some() || projected.head_guess.is_some())
                    && half.check().is_ok()
                {
                    projected.head_guess = None;
                    reconstructed = self.warm_start(&projected, None, half)?;
                }
                if let Some(reconstructed) = reconstructed {
                    // Subdividing time steps cannot repair a limit violation;
                    // let dispatch adjust flows instead.
                    reference = Some(if reconstructed.validation.feasible {
                        self.resolve_controls(
                            reconstructed,
                            &projected,
                            &options.time_accuracy,
                            half,
                        )?
                    } else {
                        reconstructed
                    });
                }
                adapted = Some(projected);
            }
            trace.record(SearchStep::WarmStart(reference.as_ref().map(Trial::of)));
        }
        let mut best = (reference.take_if(|s| s.is_verified())).and_then(VerifiedSchedule::new);
        let search = match &best {
            Some(plan) => Search::Improve(plan, scope),
            None => {
                let seed = match (&reference, &adapted) {
                    (Some(plan), _) => Candidate::from_schedule(self, plan).ok(),
                    (None, Some(controls)) => Candidate::from_controls(self, controls).ok(),
                    (None, None) => None,
                };
                Search::Cold(seed.map(Box::new))
            }
        };
        let (relaxation, found) =
            self.search_plans(search, options, max_relative_gap, trace, deadline);
        if let Some(plan) = found
            && best.as_ref().is_none_or(|b| plan.objective > b.objective)
        {
            best = Some(plan);
        }
        let relaxation = match relaxation {
            Err(error) if !error.failed_attempt() => return Err(error),
            attempted => attempted,
        };
        let schedule = if best.is_none()
            && let Some(controls) = self.prescribed_controls()
            && deadline.remaining() > 0.
        {
            // With every decision prescribed there is nothing to search. Dispatch
            // solves the equations directly, whatever the relaxation concluded.
            let mut budget = options.clone();
            budget.time_limit = deadline.remaining();
            let result = self.dispatch(controls, None, &budget, deadline);
            trace.record(SearchStep::Dispatch(result.as_ref().ok().map(Trial::of)));
            VerifiedSchedule::new(result?)
        } else if let Some(plan) = best.as_deref().or(reference.as_ref()) {
            // The search values plans only as accurately as it needs to compare them.
            match (self.refine_final(plan, options, trace, deadline)?, best) {
                (Some(refined), Some(best)) if refined.objective < best.objective => Some(best),
                (refined, best) => refined.or(best),
            }
        } else {
            None
        };
        Ok(Found {
            schedule,
            relaxation,
        })
    }

    /// Reconstruct saved controls, on their own time partitions when given,
    /// or else on those of the case, refined where a hydraulic step fails.
    /// Forecast and operating changes can invalidate a start, which is then
    /// dropped.
    pub(super) fn warm_start(
        &self,
        controls: &Controls,
        time: Option<&ScheduleTime>,
        deadline: Deadline,
    ) -> Result<Option<Schedule>, Error> {
        let result = match time {
            Some(time) => self
                .on_time(time, deadline)
                .and_then(|problem| problem.reconstruct_before(controls, deadline)),
            None => match self.reconstruct_before(controls, deadline) {
                Err(Error::HydraulicStep { .. }) => self
                    .reconstruct_refining(controls, self.time.steps(), deadline)
                    .map(|(_, schedule)| schedule),
                other => other,
            },
        };
        match result {
            Ok(schedule) => Ok(Some(schedule)),
            Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => Ok(None),
            Err(error) => Err(error),
        }
    }

    /// Search the plans of the case, each dispatched on its own adaptive time
    /// steps. Returns the best verified schedule.
    fn search_plans(
        &self,
        search: Search<'_>,
        options: &SolveOptions,
        max_relative_gap: f64,
        trace: &mut Trace,
        deadline: Deadline,
    ) -> (Result<Relaxation, Error>, Option<VerifiedSchedule>) {
        // The search values plans here, on other threads.
        let shared = std::sync::Mutex::new((trace, None::<VerifiedSchedule>));
        let dispatch = |candidate: &Candidate| -> Option<f64> {
            let mut budget = options.clone();
            budget.time_limit = deadline.remaining();
            if budget.time_limit <= 0.01 {
                return None;
            }
            let mut value: Option<f64> = None;
            let mut consider = |plan: &Schedule| {
                let (trace, best) = &mut *shared.lock().unwrap();
                trace.record(SearchStep::Dispatch(Some(Trial::of(plan))));
                if let Some(plan) = VerifiedSchedule::new(plan.clone()) {
                    value = Some(value.map_or(plan.objective, |v| v.max(plan.objective)));
                    if best.as_ref().is_none_or(|s| plan.objective >= s.objective) {
                        *best = Some(plan);
                    }
                }
            };
            let result = match &candidate.controls {
                Some(controls) => self.refine_until(
                    controls,
                    Some(&candidate.plan),
                    &budget,
                    deadline,
                    &mut consider,
                ),
                None => {
                    self.dispatch_plan(candidate.plan.clone(), &budget, deadline, &mut consider)
                }
            };
            if let Ok(plan) = result {
                consider(&plan);
            }
            value
        };
        let relaxation = self.solve_relaxation(search, deadline, max_relative_gap, &dispatch);
        (relaxation, shared.into_inner().unwrap().1)
    }

    /// Discrete controls when the input fixes every one of them: unit states
    /// by limits, single-position gates, and no river
    /// operating states.
    fn prescribed_controls(&self) -> Option<DiscreteControls> {
        if !self.limits.rivers.is_empty() {
            return None;
        }
        let units = self.data.operating.units.iter();
        let unit_on = units
            .map(|intervals| intervals.iter().map(|interval| interval.forced).collect())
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
            river_on: vec![vec![]; self.case().system.rivers.len()],
        })
    }

    /// Dispatch once more from the controls of `plan` with the remaining time.
    /// Failure is an error only if `plan` is not verified itself.
    fn refine_final(
        &self,
        plan: &Schedule,
        options: &SolveOptions,
        trace: &mut Trace,
        deadline: Deadline,
    ) -> Result<Option<VerifiedSchedule>, Error> {
        let remaining = options.time_limit - trace.started.elapsed().as_secs_f64();
        if remaining <= 0.01 {
            return Ok(None);
        }
        let start = StartingPoint::from_schedule(self, plan)?;
        let mut budget = options.clone();
        budget.time_limit = remaining;
        let refined = self.dispatch(start.controls.clone(), Some(&start), &budget, deadline);
        trace.record(SearchStep::Refinement(refined.as_ref().ok().map(Trial::of)));
        match refined {
            Err(error) if error.failed_replay() && plan.is_verified() => Ok(None),
            refined => refined.map(VerifiedSchedule::new),
        }
    }
}
