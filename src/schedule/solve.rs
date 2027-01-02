//! Full-grid unit commitment and dispatch.
//!
//! ```text
//! 1. warm start     reconstruct the starting controls
//! 2. search         until a first schedule is verified, then again from it:
//!                   branch and bound over unit, gate and river decisions,
//!                   each complete plan valued by nonlinear dispatch
//! 3. refine         dispatch the best schedule once more
//! ```
//!
//! Every returned schedule passes independent reconstruction and replay.
//! The search is that of `optimization::bound`, on the operating grid.
//! Each step is recorded with its elapsed time in a `SearchLog`, and told to
//! `progress` as it finishes.

use super::{
    outcome::{SearchEvent, SearchLog, SearchStep, Trial, excess},
    search::{Incumbent, Progress, Start},
};
use crate::optimization::bound::{Candidate, Goal, Known, Relaxation, Search, Value};
use crate::{
    Controls, Error, PreparedProblem, Schedule, ScheduleTime, SolveOptions, VerifiedSchedule,
    deadline::Deadline,
    optimization::start::{DiscreteControls, StartingPoint},
};
use std::time::Instant;

fn better(plan: &VerifiedSchedule, than: &Option<VerifiedSchedule>) -> bool {
    (than.as_ref()).is_none_or(|than| plan.objective > than.objective)
}

/// What is known of a search while it runs.
pub(super) struct Trace<'o> {
    pub started: Instant,
    pub deadline: Deadline,
    pub log: SearchLog,
    /// The unverified schedule that lies least far outside its limits.
    pub nearest: Option<Schedule>,
    progress: Option<Progress<'o>>,
    incumbent: Option<Incumbent<'o>>,
    incumbent_value: Option<f64>,
}

impl<'o> Trace<'o> {
    pub(super) fn new(
        time_limit: f64,
        until: Option<Instant>,
        progress: Option<Progress<'o>>,
        incumbent: Option<Incumbent<'o>>,
    ) -> Self {
        let started = Instant::now();
        Self {
            started,
            deadline: until
                .map_or_else(Deadline::default, Deadline::at)
                .within(started, time_limit),
            log: SearchLog::default(),
            nearest: None,
            progress,
            incumbent,
            incumbent_value: None,
        }
    }

    fn found(&mut self, step: SearchStep, schedule: &Schedule, trial: Trial) {
        if !trial.verified && (self.nearest.as_ref()).is_none_or(|s| excess(schedule) < excess(s)) {
            self.nearest = Some(schedule.clone());
        }
        let improved = trial.verified
            && self.incumbent.is_some()
            && self.deadline.remaining() > 0.
            && self
                .incumbent_value
                .is_none_or(|best| schedule.objective > best);
        self.record(step, Ok(trial));
        if improved && let Some(incumbent) = &mut self.incumbent {
            self.incumbent_value = Some(schedule.objective);
            incumbent(schedule, &self.log);
        }
    }

    fn record(&mut self, step: SearchStep, result: Result<Trial, String>) {
        let event = SearchEvent {
            elapsed: self.started.elapsed(),
            step,
            result,
        };
        if let Some(progress) = &mut self.progress {
            progress(&event);
        }
        self.log.events.push(event);
    }
}

/// The warm start finishes by this share of the allowance.
const INITIALIZATION_SHARE: f64 = 0.5;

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
        start: Option<&Start>,
        goal: Goal,
        trace: &mut Trace<'_>,
    ) -> Result<Found, Error> {
        let deadline = trace.deadline;
        let mut reference = None;
        let mut adapted = None;
        if let Some(Start { controls, times }) = start {
            let time = times.as_ref().map(|(_, steps)| steps);
            // Keep the second half of the time for commitment and dispatch.
            let half = deadline.within(
                trace.started,
                (deadline.remaining() + trace.started.elapsed().as_secs_f64())
                    * INITIALIZATION_SHARE,
            );
            if let Some(mut projected) = controls.adapt(self) {
                let mut reconstructed = self.warm_start(&projected, time, half);
                if reconstructed.as_ref().is_err_and(unusable_start)
                    && (time.is_some() || projected.head_guess.is_some())
                    && half.check().is_ok()
                {
                    projected.head_guess = None;
                    reconstructed = self.warm_start(&projected, None, half);
                }
                match reconstructed {
                    // Subdividing time steps cannot repair a limit violation;
                    // let dispatch adjust flows instead.
                    Ok(schedule) if !schedule.validation.feasible => reference = Some(schedule),
                    Ok(schedule) => {
                        let accuracy = &options.time_accuracy;
                        reference =
                            Some(self.resolve_controls(schedule, &projected, accuracy, half)?);
                    }
                    Err(error) if unusable_start(&error) => {
                        trace.record(SearchStep::WarmStart, Err(error.to_string()));
                    }
                    Err(error) => return Err(error),
                }
                adapted = Some(projected);
            } else {
                let message = "the case allows no unit states and gate positions near the start";
                trace.record(SearchStep::WarmStart, Err(message.into()));
            }
            if let Some(schedule) = &reference {
                trace.found(SearchStep::WarmStart, schedule, Trial::of(self, schedule));
            }
        }
        let verified = reference.take_if(|s| s.is_verified());
        let mut best = verified.and_then(|s| VerifiedSchedule::new(s).ok());
        let cold = best.is_none();
        let first = match &best {
            Some(plan) => Search::Improve(self.compared(plan), options.scope),
            None => {
                let seed = match (&reference, &adapted) {
                    (Some(plan), _) => Candidate::from_schedule(self, plan).ok(),
                    (None, Some(controls)) => Candidate::from_controls(self, controls).ok(),
                    (None, None) => None,
                };
                Search::Cold(seed.map(Box::new))
            }
        };
        let (mut relaxation, found) =
            self.search_plans(first, options, goal, trace, deadline, None);
        best = found.filter(|plan| better(plan, &best)).or(best);
        // The first schedule narrows the volumes that a better one can reach.
        if cold
            && let (Ok(bound), Some(plan)) = (&mut relaxation, &best)
            && let compared = self.compared(plan)
            && !goal.reached(bound.upper_bound, compared.on_case)
            && deadline.remaining() > 0.
        {
            let (again, known) = (Search::Improve(compared, options.scope), bound.known.take());
            let (closer, found) = self.search_plans(again, options, goal, trace, deadline, known);
            if let Ok(closer) = closer
                && closer.upper_bound < bound.upper_bound
            {
                bound.upper_bound = closer.upper_bound;
            }
            best = found.filter(|plan| better(plan, &best)).or(best);
        }
        let relaxation = match relaxation {
            Err(error) if best.is_none() && !error.failed_attempt() => return Err(error),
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
            self.conclude(SearchStep::Dispatch, result, trace)?
        } else if let Some(plan) = best.as_deref().or(reference.as_ref()) {
            if trace.incumbent.is_some()
                && goal.tighten
                && let (Some(verified), Ok(bound)) = (&best, &relaxation)
                && goal.reached(bound.upper_bound, self.compared(verified).on_case)
            {
                return Ok(Found {
                    schedule: best,
                    relaxation,
                });
            }
            // The search values plans only as accurately as it needs to compare them.
            let refined = match self.refine_final(plan, options, trace, deadline) {
                // The log tells of it.
                Err(_) if best.is_some() => None,
                refined => refined?,
            };
            match (refined, best) {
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

    /// Record a dispatch. An attempt that failed is no schedule, and not a
    /// failure of the search.
    fn conclude(
        &self,
        step: SearchStep,
        result: Result<Schedule, Error>,
        trace: &mut Trace<'_>,
    ) -> Result<Option<VerifiedSchedule>, Error> {
        match result {
            Ok(schedule) => {
                trace.found(step, &schedule, Trial::of(self, &schedule));
                Ok(VerifiedSchedule::new(schedule).ok())
            }
            Err(error) => {
                trace.record(step, Err(error.to_string()));
                if error.failed_replay() {
                    Ok(None)
                } else {
                    Err(error)
                }
            }
        }
    }

    /// Reconstruct starting controls, on their own time partitions when given,
    /// or else on those of the case, refined where a hydraulic step fails.
    pub(super) fn warm_start(
        &self,
        controls: &Controls,
        time: Option<&ScheduleTime>,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        match time {
            Some(time) => self
                .on_time(time, deadline)
                .and_then(|problem| problem.reconstruct_before(controls, deadline)),
            None => match self.reconstruct_before(controls, deadline) {
                Err(Error::HydraulicStep { .. }) => self
                    .reconstruct_refining(controls, self.time.steps(), deadline)
                    .map(|(_, schedule)| schedule),
                other => other,
            },
        }
    }

    /// Search the plans of the case, each dispatched on its own adaptive time
    /// steps. Returns the best verified schedule.
    fn search_plans(
        &self,
        search: Search<'_>,
        options: &SolveOptions,
        goal: Goal,
        trace: &mut Trace<'_>,
        deadline: Deadline,
        known: Option<Known>,
    ) -> (Result<Relaxation, Error>, Option<VerifiedSchedule>) {
        // The search values plans here, on other threads.
        let shared = std::sync::Mutex::new((trace, None::<VerifiedSchedule>));
        let dispatch = |candidate: &Candidate| -> Value {
            let mut budget = options.clone();
            budget.time_limit = deadline.remaining();
            if budget.time_limit <= 0.01 {
                return Value::default();
            }
            let mut value = Value::default();
            let mut consider = |plan: &Schedule| {
                let trial = Trial::of(self, plan);
                if plan.is_verified() {
                    value = value.max(Value {
                        income: Some(plan.objective),
                        on_case: self.compared(plan).on_case,
                    });
                }
                let (trace, best) = &mut *shared.lock().unwrap();
                trace.found(SearchStep::Dispatch, plan, trial);
                if let Ok(plan) = VerifiedSchedule::new(plan.clone())
                    && better(&plan, best)
                {
                    *best = Some(plan);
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
            match result {
                // `consider` has seen each verified plan.
                Ok(plan) if plan.is_verified() => {}
                Ok(plan) => consider(&plan),
                Err(error) => {
                    let (trace, _) = &mut *shared.lock().unwrap();
                    trace.record(SearchStep::Dispatch, Err(error.to_string()));
                }
            }
            value
        };
        let relaxation = self.relax(search, deadline, goal, &dispatch, known);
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
    fn refine_final(
        &self,
        plan: &Schedule,
        options: &SolveOptions,
        trace: &mut Trace<'_>,
        deadline: Deadline,
    ) -> Result<Option<VerifiedSchedule>, Error> {
        let mut budget = options.clone();
        budget.time_limit = deadline.remaining();
        if budget.time_limit <= 0.01 {
            return Ok(None);
        }
        let start = StartingPoint::from_schedule(self, plan)?;
        let refined = self.dispatch(start.controls.clone(), Some(&start), &budget, deadline);
        self.conclude(SearchStep::Refinement, refined, trace)
    }
}

/// Changes of the inputs can invalidate a start, which is then dropped.
fn unusable_start(error: &Error) -> bool {
    error.failed_replay() || matches!(error, Error::Input(_))
}
