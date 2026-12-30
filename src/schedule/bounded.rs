//! The ordinary search together with its upper bound.
//!
//! The bound holds for the time steps of the case. A schedule keeps the steps
//! that each of its hydraulic systems needs, which can be finer. Its income
//! then differs from that of the same controls on the case's steps by the
//! error of these. See [`ObjectiveBound::value_on_case_steps`].

use super::{
    outcome::{Attempt, FailedSearch, Solution, SolveError},
    search::Observer,
    solve::{Found, StartRef, Trace},
};
use crate::{
    BoundScope, Error, ObjectiveBound, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    optimization::bound::{Search, relative_gap},
};
use std::time::{Duration, Instant};

impl PreparedProblem<'_> {
    /// Bound the objective on the time steps of the case, and compare the
    /// supplied schedule, reconstructed on its own steps. The bound does not
    /// concern the continuous-time problem. The allowance in seconds covers the
    /// linear and spatial solves.
    pub fn objective_bound(
        &self,
        schedule: &Schedule,
        scope: BoundScope,
        time_limit: f64,
    ) -> Result<ObjectiveBound, Error> {
        let allowance = Duration::try_from_secs_f64(time_limit)
            .ok()
            .filter(|time| !time.is_zero())
            .ok_or_else(|| {
                Error::Input("objective bound needs a positive finite allowance".into())
            })?;
        let schedule = self.feasible_start(schedule)?;
        let deadline = Deadline::after(Instant::now(), allowance.as_secs_f64());
        let relaxation =
            self.solve_relaxation(Search::Bound(&schedule, scope), deadline, 0., &|_| None)?;
        ObjectiveBound::new(self, &schedule, scope, &relaxation)
    }

    /// Search plans of the case, from a start if there is one.
    pub(super) fn solve_case(
        &self,
        start: Option<StartRef>,
        options: &SolveOptions,
        observer: Option<Observer<'_>>,
    ) -> Result<Solution, SolveError> {
        let mut trace = Trace::new(Instant::now(), observer);
        let found = self.find_and_bound(start, options, &mut trace);
        trace.log.elapsed = trace.started.elapsed();
        self.conclude_search(found, options, trace)
    }

    fn find_and_bound(
        &self,
        start: Option<StartRef>,
        options: &SolveOptions,
        trace: &mut Trace<'_>,
    ) -> Result<Found, Error> {
        options.validate()?;
        if options.scope == BoundScope::ScheduleUnitCommitment && start.is_none() {
            return Err(Error::Input(
                "ScheduleUnitCommitment requires a starting schedule or controls".into(),
            ));
        }
        let deadline = Deadline::after(trace.started, options.time_limit);
        // A gap finer than the time steps can resolve is not sought unless asked.
        let target_gap = options
            .max_relative_gap
            .unwrap_or(options.time_accuracy.relative_objective);
        let mut found = self.search_schedule(options, start, options.scope, target_gap, trace)?;
        // When a gap is requested, linear programs can overestimate generation.
        // With a verified schedule, continue with the spatial model. A failure
        // here keeps the bound from the first pass.
        if let Some(max_relative_gap) = options.max_relative_gap
            && options.scope == BoundScope::Case
            && let (Some(schedule), Ok(relaxation)) = (&found.schedule, &found.relaxation)
            && relative_gap(relaxation.upper_bound, schedule.objective) > max_relative_gap
            && deadline.remaining() > 0.01
        {
            let search = Search::Tighten(schedule, relaxation.upper_bound);
            if let Ok(tighter) =
                self.solve_relaxation(search, deadline, max_relative_gap, &|_| None)
                && tighter.upper_bound < relaxation.upper_bound
            {
                found.relaxation = Ok(tighter);
            }
        }
        Ok(found)
    }

    /// A verified schedule is a solution, whatever became of the bound. Without
    /// one, the relaxation tells whether none exists.
    pub(super) fn conclude_search(
        &self,
        found: Result<Found, Error>,
        options: &SolveOptions,
        trace: Trace<'_>,
    ) -> Result<Solution, SolveError> {
        let mut log = trace.log;
        let (error, upper_bound) = match found {
            Ok(Found {
                schedule: Some(schedule),
                relaxation,
            }) => {
                let bound = relaxation
                    .and_then(|r| ObjectiveBound::new(self, &schedule, options.scope, &r));
                log.bound_failure = bound.as_ref().err().map(ToString::to_string);
                return Ok(Solution {
                    schedule,
                    bound: bound.ok(),
                    log,
                });
            }
            Ok(Found {
                schedule: None,
                relaxation: Ok(relaxation),
            }) => {
                let error = Error::NoSolution("no plan passed verification".into());
                (error, Some(relaxation.upper_bound))
            }
            Ok(Found {
                schedule: None,
                relaxation: Err(error),
            }) => {
                log.bound_failure = Some(error.to_string());
                (error, None)
            }
            Err(error) => (error, None),
        };
        let deadline = Deadline::after(trace.started, options.time_limit);
        let search = FailedSearch {
            nearest: trace.nearest.map(|schedule| Attempt {
                violations: self.violations(&schedule).unwrap_or_default(),
                schedule,
            }),
            upper_bound,
            out_of_time: matches!(error, Error::TimeLimit) || deadline.remaining() <= 0.01,
            log,
        };
        Err(SolveError::new(error, search))
    }

    /// A supplied schedule reconstructed on its own steps with the inputs of
    /// this case.
    fn feasible_start(&self, schedule: &Schedule) -> Result<Schedule, Error> {
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        self.warm_start(
            &schedule.controls()?,
            Some(&schedule.time),
            Deadline::default(),
        )
        .ok()
        .filter(|s| s.validation.feasible && s.objective.is_finite())
        .ok_or_else(|| Error::Input("objective bounds require a feasible schedule".into()))
    }
}
