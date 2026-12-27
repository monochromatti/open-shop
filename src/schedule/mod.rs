//! Stateful Rust interface to scheduling an immutable prepared watercourse.

mod bounded;
pub use bounded::BoundedReport;
mod dispatch;
mod inflow;
pub use inflow::InflowValues;
mod observe;
pub use observe::Observed;
pub(crate) mod refinement;
mod state;
pub(crate) mod trajectory;

use crate::{
    BoundScope, BoundedSchedule, Controls, Error, ObjectiveBound, ObjectiveComponents,
    PreparedProblem, Reading, RiverReleaseHistory, Schedule, ScheduleCase, SolveOptions,
    TimeAccuracy, TimeIntegrationError,
};
use std::borrow::Cow;

pub(crate) mod solution;
mod solve;
pub use solve::{SearchEvent, SearchStep, SolveReport, Trial};

#[cfg(test)]
mod tests;

/// Hydropower planning session. A successful solve retains verified controls
/// for subsequent forecast updates and rolling-horizon solves.
pub struct SchedulingProblem<'a> {
    pub(crate) problem: PreparedProblem<'a>,
    plan: Option<state::Plan>,
    schedule: Option<Schedule>,
}

impl<'a> SchedulingProblem<'a> {
    /// Validate inputs and prepare the network and time partitions.
    pub fn new(case: &'a ScheduleCase) -> Result<Self, Error> {
        Ok(Self {
            problem: PreparedProblem::new(case)?,
            plan: None,
            schedule: None,
        })
    }

    /// Like `new`, but the problem owns its case.
    pub fn from_owned(case: ScheduleCase) -> Result<Self, Error> {
        Ok(Self {
            problem: PreparedProblem::prepare(Cow::Owned(case))?,
            plan: None,
            schedule: None,
        })
    }

    /// Current input data, including any executed history.
    pub fn case(&self) -> &ScheduleCase {
        self.problem.case()
    }

    /// Optimize the current inputs, starting from any compatible saved
    /// controls. The report holds the schedule and the timed search steps,
    /// including the time to the first verified schedule.
    pub fn solve(&mut self, options: &SolveOptions) -> Result<SolveReport, Error> {
        let report = self.problem.solve_schedule(options, self.start())?;
        self.remember(&report.schedule, &options.time_accuracy)?;
        Ok(report)
    }

    fn start(&self) -> Option<solve::Start<'_>> {
        let plan = self.plan.as_ref()?;
        let time = plan.time.as_ref().map(|t| (t, plan.transport_substeps));
        Some((&plan.controls, time))
    }

    /// Run the search of `solve` until a case-wide numerical upper bound is
    /// within `max_relative_gap` of a verified schedule, then tighten the
    /// bound in the time that is left. The report holds the best verified
    /// schedule with its bound even when the gap exceeds the target, but only
    /// a schedule within the target is saved.
    ///
    /// The bound holds for the time steps of the case, and the gap compares it
    /// with the schedule's controls on the same steps. The schedule itself can
    /// need finer ones. See [`ObjectiveBound::value_on_case_steps`]. All steps
    /// share the cooperative time limit in `options`. Invalid input and solver
    /// failures, including the absence of any finite bound, are errors.
    pub fn solve_with_gap(
        &mut self,
        options: &SolveOptions,
        max_relative_gap: f64,
    ) -> Result<BoundedReport, Error> {
        if !max_relative_gap.is_finite() || max_relative_gap < 0. {
            return Err(Error::Input(
                "relative gap must be finite and nonnegative".into(),
            ));
        }
        let report = self
            .problem
            .solve_bounded_case(self.start(), options, max_relative_gap)?;
        if let Some(result) = &report.verified
            && result.bound.relative_gap <= max_relative_gap
        {
            self.remember(&result.schedule, &options.time_accuracy)?;
        }
        Ok(report)
    }

    /// Improve continuous dispatch while holding discrete decisions fixed.
    /// A verified starting schedule is retained if refinement fails or lowers revenue.
    pub fn refine(&self, controls: &Controls, options: &SolveOptions) -> Result<Schedule, Error> {
        self.problem.refine(controls, options)
    }

    /// Reconstruct prescribed controls without optimization.
    /// Feasibility refers to the reconstruction grid; use `validate_replay`
    /// to also check time convergence.
    pub fn reconstruct(&self, controls: &Controls) -> Result<Schedule, Error> {
        self.problem.reconstruct(controls)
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

    /// Bound the objective on the time steps of the case and compare a schedule.
    /// The time allowance is for the bound alone.
    pub fn objective_bound(
        &self,
        schedule: &Schedule,
        scope: BoundScope,
        time_limit: f64,
    ) -> Result<ObjectiveBound, Error> {
        self.problem.objective_bound(schedule, scope, time_limit)
    }

    /// Improve a feasible schedule with the search of `solve`. The bound and
    /// dispatch share the time allowance.
    pub fn improve_with_bound(
        &self,
        schedule: &Schedule,
        scope: BoundScope,
        options: &SolveOptions,
    ) -> Result<BoundedSchedule, Error> {
        self.problem.improve_with_bound(schedule, scope, options)
    }

    /// Compute the economic components of the schedule in the input currency.
    pub fn objective_components(&self, schedule: &Schedule) -> Result<ObjectiveComponents, Error> {
        self.problem.objective_components(schedule)
    }

    /// Measure quantities on a schedule of this case. Each value is what the
    /// bounds of a limit with the same reading are compared with. Without a
    /// window, storage and level are read at every step of the schedule; in
    /// operating intervals or periods, at the beginning of each.
    pub fn observe(
        &self,
        schedule: &Schedule,
        readings: &[Reading],
    ) -> Result<Vec<Observed>, Error> {
        let case = self.case();
        if schedule.operating_grid != case.grid {
            return Err(Error::Input(
                "the schedule has a different operating grid".into(),
            ));
        }
        schedule.time.validate_schedule(schedule)?;
        let plant_units = &self.problem.data.topology.plant_units;
        (readings.iter())
            .map(|reading| observe::observe(case, plant_units, schedule, reading))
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

    /// Continue at an operating boundary after the start, preserving executed
    /// controls as physical history. Time remains absolute. At the end of the
    /// horizon the grid of the result has a single time.
    pub fn restart_case(&self, schedule: &Schedule, time: f64) -> Result<ScheduleCase, Error> {
        self.problem.restart_case(schedule, time)
    }
}
