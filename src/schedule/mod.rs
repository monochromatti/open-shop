//! Rust interface to scheduling a prepared watercourse.

mod bounded;
mod continuation;
mod dispatch;
mod observe;
mod outcome;
pub(crate) mod refinement;
mod search;
pub(crate) mod trajectory;
mod validation;
mod violations;

use crate::{
    BoundScope, Controls, Error, Limit, LimitOutcome, ObjectiveBound, ObjectiveComponents,
    PreparedProblem, RiverReleaseHistory, Schedule, ScheduleCase, SolveOptions, TimeAccuracy,
    TimeIntegrationError, VerifiedSchedule,
};
use std::{borrow::Cow, time::Instant};

pub(crate) mod solution;
mod solve;
pub use outcome::{
    FailedSearch, SearchEvent, SearchLog, SearchStep, Solution, SolveError, Trial,
    UnverifiedSchedule,
};
pub use search::{SearchBuilder, Start};
pub use violations::Violation;

#[cfg(test)]
mod tests;

/// A scheduling case, checked and prepared. It does not change: a search
/// returns its schedule, and [`start_for`](Self::start_for) carries one to
/// another case.
pub struct Problem<'a> {
    pub(crate) problem: PreparedProblem<'a>,
}

impl<'a> Problem<'a> {
    /// Validate inputs and prepare the network and time partitions.
    pub fn new(case: &'a ScheduleCase) -> Result<Self, Error> {
        let problem = PreparedProblem::new(case)?;
        Ok(Self { problem })
    }

    /// Like `new`, but the problem owns its case.
    pub fn from_owned(case: ScheduleCase) -> Result<Self, Error> {
        let problem = PreparedProblem::prepare(Cow::Owned(case))?;
        Ok(Self { problem })
    }

    /// Like [`Self::from_owned`], but stop preparation at a shared deadline.
    pub fn from_owned_before(case: ScheduleCase, deadline: Instant) -> Result<Self, Error> {
        let problem = PreparedProblem::prepare_before(
            Cow::Owned(case),
            crate::deadline::Deadline::at(deadline),
        )?;
        Ok(Self { problem })
    }

    /// The same case and decisions on the time steps of a schedule. The steps of
    /// all pressure systems are merged, so a system can get finer ones than it had.
    ///
    /// A bound on these steps concerns the schedule even if it needs finer steps than
    /// the case. Only if merging them puts it just past a limit is there still no
    /// gap. Bounds on different steps are not comparable, so use one
    /// such problem to compare schedules.
    pub fn with_steps_of(&self, schedule: &Schedule) -> Result<Problem<'a>, Error> {
        let problem = self.problem.with_steps_of(schedule)?;
        Ok(Problem { problem })
    }

    pub fn case(&self) -> &ScheduleCase {
        self.problem.case()
    }

    /// Find the best schedule: [`search`](Self::search) without further choices.
    pub fn solve(&self, options: &SolveOptions) -> Result<Solution, SolveError> {
        self.search(options).run()
    }

    /// A search that can start from an earlier schedule and report each step as
    /// it finishes.
    pub fn search<'p>(&'p self, options: &'p SolveOptions) -> SearchBuilder<'p> {
        SearchBuilder::new(&self.problem, options)
    }

    /// What a schedule of this case breaks, by the name of the limit or of the
    /// object and its quantity, the worst first. Each name appears once, where
    /// it is farthest outside. A schedule that keeps every limit on its own time
    /// steps but is not verified is replayed on finer ones. If these only change
    /// it by more than the accuracy it breaks nothing, but is not verified either.
    pub fn violations(&self, schedule: &Schedule) -> Result<Vec<Violation>, Error> {
        self.problem.violations(schedule)
    }

    /// Improve continuous dispatch while holding discrete decisions fixed.
    /// A verified starting schedule is retained if refinement fails or lowers revenue.
    /// [`Schedule::is_verified`] tells whether the result keeps every limit.
    pub fn refine(&self, controls: &Controls, options: &SolveOptions) -> Result<Schedule, Error> {
        self.problem.refine(controls, options)
    }

    /// Reconstruct prescribed controls without optimization.
    /// Feasibility refers to the reconstruction grid; use `verify` to also
    /// check finer steps.
    pub fn reconstruct(&self, controls: &Controls) -> Result<Schedule, Error> {
        self.problem.reconstruct(controls)
    }

    /// Reconstruct the controls of a schedule on its own time steps, and replay
    /// them on finer ones. The inner error tells what the schedule breaks, the
    /// outer one why it could not be checked.
    pub fn verify(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
    ) -> Result<Result<VerifiedSchedule, UnverifiedSchedule>, Error> {
        let controls = self.problem.held_controls(schedule)?;
        let checked = self.problem.verify(&controls, &schedule.time, accuracy)?;
        Ok(VerifiedSchedule::new(checked).map_err(|s| self.problem.unverified(s)))
    }

    /// Independently integrate controls on finer hydraulic and transport partitions.
    /// Feasibility and time convergence are separate checks, not a proof of continuous-time optimality.
    pub fn validate_replay(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
    ) -> Result<(Schedule, TimeIntegrationError), Error> {
        self.problem.validate_replay(schedule, accuracy)
    }

    /// Bound the objective on the time steps of the problem and compare a schedule.
    /// There is no gap if the schedule needs finer steps: see [`Self::with_steps_of`].
    /// The time allowance is for the bound alone.
    pub fn objective_bound(
        &self,
        schedule: &Schedule,
        scope: BoundScope,
        time_limit: f64,
    ) -> Result<ObjectiveBound, Error> {
        self.problem.objective_bound(schedule, scope, time_limit)
    }

    /// Compute the economic components of the schedule in the input currency.
    pub fn objective_components(&self, schedule: &Schedule) -> Result<ObjectiveComponents, Error> {
        self.problem.objective_components(schedule)
    }

    /// What limits without bounds report of a schedule of this case, in the
    /// unit of their bounds, for any measure and window within the horizon.
    pub fn observe(
        &self,
        schedule: &Schedule,
        limits: &[Limit],
    ) -> Result<Vec<LimitOutcome>, Error> {
        let case = self.case();
        if schedule.operating_grid != case.grid {
            return Err(Error::Input(
                "the schedule has another operating grid".into(),
            ));
        }
        schedule.time.validate_schedule(schedule)?;
        let plants = &self.problem.data.topology.plants;
        (limits.iter())
            .map(|l| observe::observe(case, plants, schedule, l))
            .collect()
    }

    /// Include the supplied and reconstructed releases of a directed reach.
    pub fn river_release_history(
        &self,
        schedule: &Schedule,
        river: &str,
    ) -> Result<RiverReleaseHistory, Error> {
        self.problem.river_release_history(schedule, river)
    }

    /// The decisions of a schedule of this case as the start of a search in
    /// `other`, with times mapped by `t_other = t_this + shift` hours.
    ///
    /// Without a shift, and if `other` has the same objects and the last
    /// operating intervals of this case, or all of them, the start keeps the
    /// time steps, reserve offers and heads. Otherwise the decisions are mapped
    /// as by [`Controls::for_case`].
    pub fn start_for(
        &self,
        schedule: &Schedule,
        other: &ScheduleCase,
        shift: f64,
    ) -> Result<Start, Error> {
        Start::for_case(schedule, &self.problem, other, shift)
    }

    /// Continue at an operating boundary after the start, preserving executed
    /// controls as physical history. Time remains absolute. At the end of the
    /// horizon the grid of the result has a single time.
    pub fn restart_case(&self, schedule: &Schedule, time: f64) -> Result<ScheduleCase, Error> {
        self.problem.restart_case(schedule, time)
    }
}
