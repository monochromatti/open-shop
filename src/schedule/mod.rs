//! Stateful Rust interface to scheduling an immutable prepared watercourse.

mod bounded;
pub use bounded::{BoundedOutcome, BoundedReport};
mod dispatch;
mod inflow;
pub use inflow::InflowValues;
pub(crate) mod refinement;
mod restart;
mod state;
pub(crate) mod trajectory;

use crate::{
    BoundScope, BoundedSchedule, Controls, Error, ObjectiveBound, ObjectiveComponents,
    PreparedProblem, RiverReleaseHistory, Schedule, ScheduleCase, SolveOptions, TimeAccuracy,
    TimeIntegrationError,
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

    /// Optimize the current inputs, using any compatible controls retained
    /// from the last verified solve.
    pub fn solve(&mut self, options: &SolveOptions) -> Result<Schedule, Error> {
        self.solve_report(options).map(|report| report.schedule)
    }

    /// Solve as `solve` and also return the timed search steps, including the
    /// time to the first verified schedule.
    pub fn solve_report(&mut self, options: &SolveOptions) -> Result<SolveReport, Error> {
        let report = self.problem.solve_schedule(options, self.start())?;
        self.remember(&report.schedule, &options.time_accuracy)?;
        Ok(report)
    }

    fn start(&self) -> Option<solve::Start<'_>> {
        let plan = self.plan.as_ref()?;
        Some((&plan.controls, Some((&plan.time, plan.transport_substeps))))
    }

    /// Run the same case-wide search as `solve_with_gap` without changing the
    /// saved plan. Inspect the verified gap even if it exceeds the target.
    /// Invalid input and solver failures (including no finite bound) are errors.
    pub fn bounded_report(
        &self,
        options: &SolveOptions,
        max_relative_gap: f64,
    ) -> Result<BoundedReport, Error> {
        if !max_relative_gap.is_finite() || max_relative_gap < 0. {
            return Err(Error::Input(
                "relative gap must be finite and nonnegative".into(),
            ));
        }
        let start = self.start();
        self.problem
            .solve_bounded_case(start, options, max_relative_gap)
    }

    /// Solve, then require a case-wide numerical upper bound within the
    /// requested relative gap. On failure the saved plan remains unchanged.
    /// The bound holds for the time steps of the case, and the gap compares it
    /// with the schedule's controls on the same steps. The schedule itself can
    /// need finer ones. See [`ObjectiveBound::value_on_case_steps`].
    ///
    /// This is the search of `solve`, and starts from the saved plan if there
    /// is one. All steps share the cooperative time limit in `options`.
    pub fn solve_with_gap(
        &mut self,
        options: &SolveOptions,
        max_relative_gap: f64,
    ) -> Result<BoundedSchedule, Error> {
        let result = match self.bounded_report(options, max_relative_gap)?.outcome {
            BoundedOutcome::Verified(result) => *result,
            BoundedOutcome::Unverified { upper_bound } => {
                return Err(Error::NoSolution(format!(
                    "no verified incumbent for case upper bound {upper_bound}"
                )));
            }
        };
        let gap = result.bound.relative_gap;
        if !gap.is_finite() || gap > max_relative_gap {
            return Err(Error::GapNotReached {
                gap,
                requested: max_relative_gap,
                verified: result.bound.feasible_value,
                upper_bound: result.bound.upper_bound,
            });
        }
        self.remember(&result.schedule, &options.time_accuracy)?;
        Ok(result)
    }

    /// Start the commitment search from physical controls on this case's grid.
    ///
    /// The controls are reconstructed with the current inputs. A schedule
    /// that passes finer replay is retained until a better schedule is found.
    /// Unit states and gate positions remain free wherever the case permits.
    pub fn solve_from(
        &mut self,
        controls: &crate::Controls,
        options: &SolveOptions,
    ) -> Result<Schedule, Error> {
        let result = self
            .problem
            .solve_schedule(options, Some((controls, None)))?
            .schedule;
        self.remember(&result, &options.time_accuracy)?;
        Ok(result)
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

    /// Include the supplied and reconstructed releases of a directed reach.
    pub fn river_release_history(
        &self,
        schedule: &Schedule,
        river: &str,
    ) -> Result<RiverReleaseHistory, Error> {
        self.problem.river_release_history(schedule, river)
    }

    /// Continue at an interior operating boundary, preserving executed controls
    /// as physical history. Time remains absolute.
    /// Arrival averaging windows and priced targets may not straddle the boundary.
    pub fn restart_case(&self, schedule: &Schedule, time: f64) -> Result<ScheduleCase, Error> {
        self.problem.restart_case(schedule, time)
    }

    /// The case whose histories hold what the schedule does until `time`. As
    /// [`Self::restart_case`], but `time` may also be the end of the horizon,
    /// where the grid of the result has a single time and another horizon can
    /// follow.
    pub fn carry_out(&self, schedule: &Schedule, time: f64) -> Result<ScheduleCase, Error> {
        self.problem.carry_out(schedule, time)
    }
}
