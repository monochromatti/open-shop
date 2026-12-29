//! The ordinary search together with its upper bound.
//!
//! The bound holds for the time steps of the case. A schedule keeps the steps
//! that each of its hydraulic systems needs, which can be finer. Its income
//! then differs from that of the same controls on the case's steps by the
//! error of these. See [`ObjectiveBound::value_on_case_steps`].

use super::solve::{Found, SolveReport, Start, Trace};
use crate::{
    BoundScope, Error, ObjectiveBound, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    optimization::bound::{Search, relative_gap},
};
use std::time::{Duration, Instant};

pub(super) struct Compared {
    pub schedule: Option<Schedule>,
    pub bound: Option<ObjectiveBound>,
    pub upper_bound: Option<f64>,
}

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
            self.solve_relaxation(Search::Bound(&schedule, scope), deadline, 0., &|_, _| {})?;
        ObjectiveBound::new(self, &schedule, scope, &relaxation)
    }

    /// Search plans of the case, starting from a saved schedule if there is one.
    pub(crate) fn solve_case(
        &self,
        start: Option<Start>,
        options: &SolveOptions,
    ) -> Result<SolveReport, Error> {
        options.validate()?;
        if options.scope == BoundScope::ScheduleUnitCommitment && start.is_none() {
            return Err(Error::Input(
                "ScheduleUnitCommitment requires a starting schedule or controls".into(),
            ));
        }
        let mut trace = Trace::new(Instant::now());
        let deadline = Deadline::after(trace.started, options.time_limit);
        // A gap finer than the time steps can resolve is not sought unless asked.
        let target_gap = options
            .max_relative_gap
            .unwrap_or(options.time_accuracy.relative_objective);
        let mut found =
            self.search_schedule(options, start, options.scope, target_gap, &mut trace)?;
        // When a gap is requested, linear programs can overestimate generation.
        // With a verified schedule, continue with the spatial model. A failure
        // here keeps the bound from the first pass.
        if let Some(max_relative_gap) = options.max_relative_gap
            && options.scope == BoundScope::Case
            && let (Some(schedule), Ok(relaxation)) = (&found.schedule, &found.relaxation)
            && schedule.validation.feasible
            && relative_gap(relaxation.upper_bound, schedule.objective) > max_relative_gap
            && deadline.remaining() > 0.01
        {
            let search = Search::Tighten(schedule, relaxation.upper_bound);
            if let Ok(tighter) =
                self.solve_relaxation(search, deadline, max_relative_gap, &|_, _| {})
                && tighter.upper_bound < relaxation.upper_bound
            {
                found.relaxation = Ok(tighter);
            }
        }
        let compared = self.compare(found, options.scope, options.max_relative_gap.is_some())?;
        Ok(SolveReport {
            schedule: compared.schedule,
            bound: compared.bound,
            upper_bound: compared.upper_bound,
            first_verified: trace.first_verified,
            elapsed: trace.started.elapsed(),
            events: trace.events,
        })
    }

    /// The verified schedule with its bound, and the upper bound. A time limit
    /// before any finite bound keeps a verified schedule without one; when no
    /// gap was requested, any relaxation failure beside a verified schedule
    /// keeps the schedule without a bound.
    pub(super) fn compare(
        &self,
        found: Found,
        scope: BoundScope,
        require_bound: bool,
    ) -> Result<Compared, Error> {
        let verified = found.schedule.filter(|s| s.validation.feasible);
        match (verified, found.relaxation) {
            (Some(schedule), Ok(relaxation)) => {
                let bound = ObjectiveBound::new(self, &schedule, scope, &relaxation)?;
                let upper_bound = bound.upper_bound;
                Ok(Compared {
                    schedule: Some(schedule),
                    bound: Some(bound),
                    upper_bound: Some(upper_bound),
                })
            }
            (Some(schedule), Err(Error::TimeLimit)) => Ok(Compared {
                schedule: Some(schedule),
                bound: None,
                upper_bound: None,
            }),
            (Some(schedule), Err(_)) if !require_bound => Ok(Compared {
                schedule: Some(schedule),
                bound: None,
                upper_bound: None,
            }),
            (None, Ok(relaxation)) => Ok(Compared {
                schedule: None,
                bound: None,
                upper_bound: Some(relaxation.upper_bound),
            }),
            (_, Err(error)) => Err(error),
        }
    }

    /// A supplied schedule reconstructed on its own steps with the inputs of
    /// this case.
    fn feasible_start(&self, schedule: &Schedule) -> Result<Schedule, Error> {
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        let time = (&schedule.time, schedule.transport_substeps);
        self.warm_start(&schedule.controls()?, Some(time), Deadline::default())?
            .filter(|s| s.validation.feasible && s.objective.is_finite())
            .ok_or_else(|| Error::Input("objective bounds require a feasible schedule".into()))
    }
}
