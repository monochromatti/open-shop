//! The ordinary search together with its upper bound.
//!
//! The bound holds for the time steps of the case. A schedule keeps the steps
//! that each of its hydraulic systems needs, which can be finer. Its income
//! then differs from that of the same controls on the case's steps by the
//! error of these. See [`ObjectiveBound::value_on_case_steps`].

use super::solve::{Found, SearchEvent, Start, Trace};
use crate::{
    BoundScope, BoundedSchedule, Error, ObjectiveBound, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    optimization::bound::{Search, relative_gap},
};
use std::time::{Duration, Instant};

/// A case-wide search, whether or not it met the requested gap. Times start
/// after case preparation and include rechecking a saved schedule.
#[derive(Debug)]
pub struct BoundedReport {
    /// The best schedule that passed reconstruction and finer replay, with its
    /// bound when one was found in time. Absent if none did, which does not
    /// establish infeasibility.
    pub verified: Option<BoundedSchedule>,
    /// Numerical upper bound on the income of every schedule on the time steps
    /// of the case, when a finite bound was found in time.
    pub upper_bound: Option<f64>,
    /// When a schedule first passed reconstruction and finer replay.
    pub first_verified: Option<Duration>,
    pub elapsed: Duration,
    /// Steps in the order they finished.
    pub events: Vec<SearchEvent>,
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
            self.solve_relaxation(Search::Bound(&schedule, scope), deadline, 0., &|_| None)?;
        ObjectiveBound::new(self, &schedule, scope, &relaxation)
    }

    /// Improve a feasible schedule with the ordinary search. `scope` can hold
    /// its unit states. The time allowance is shared by bounding and dispatch.
    pub fn improve_with_bound(
        &self,
        incumbent: &Schedule,
        scope: BoundScope,
        options: &SolveOptions,
    ) -> Result<BoundedSchedule, Error> {
        let mut trace = Trace::new(Instant::now());
        let start = self.feasible_start(incumbent)?;
        let (controls, time) = (start.controls()?, (&start.time, start.transport_substeps));
        let start = Some((&controls, Some(time)));
        let found = self.search_schedule(options, start, scope, 0., &mut trace)?;
        self.compare(found, scope)?
            .0
            .ok_or_else(|| Error::NoSolution("the supplied schedule failed finer replay".into()))
    }

    /// Search all plans of the case until the gap is met, starting from a saved
    /// schedule if there is one.
    pub(crate) fn solve_bounded_case(
        &self,
        start: Option<Start>,
        options: &SolveOptions,
        max_relative_gap: f64,
    ) -> Result<BoundedReport, Error> {
        let mut trace = Trace::new(Instant::now());
        let deadline = Deadline::after(trace.started, options.time_limit);
        let mut found = self.search_schedule(
            options,
            start,
            BoundScope::Case,
            max_relative_gap,
            &mut trace,
        )?;
        // The linear programs can overestimate generation. With a verified
        // schedule, continue with the spatial model. A failure here keeps the
        // bound from the first pass.
        if let (Some(schedule), Ok(relaxation)) = (&found.schedule, &found.relaxation)
            && schedule.validation.feasible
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
        let (verified, upper_bound) = self.compare(found, BoundScope::Case)?;
        Ok(BoundedReport {
            verified,
            upper_bound,
            first_verified: trace.first_verified,
            elapsed: trace.started.elapsed(),
            events: trace.events,
        })
    }

    /// The verified schedule with its bound, and the upper bound. A time limit
    /// before any finite bound keeps a verified schedule without one.
    pub(super) fn compare(
        &self,
        found: Found,
        scope: BoundScope,
    ) -> Result<(Option<BoundedSchedule>, Option<f64>), Error> {
        let verified = found.schedule.filter(|s| s.validation.feasible);
        match (verified, found.relaxation) {
            (Some(schedule), Ok(relaxation)) => {
                let bound = ObjectiveBound::new(self, &schedule, scope, &relaxation)?;
                let upper_bound = bound.upper_bound;
                Ok((
                    Some(BoundedSchedule {
                        schedule,
                        bound: Some(bound),
                    }),
                    Some(upper_bound),
                ))
            }
            (Some(schedule), Err(Error::TimeLimit)) => Ok((
                Some(BoundedSchedule {
                    schedule,
                    bound: None,
                }),
                None,
            )),
            (None, Ok(relaxation)) => Ok((None, Some(relaxation.upper_bound))),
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
