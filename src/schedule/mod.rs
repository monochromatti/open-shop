//! Stateful Rust interface to scheduling an immutable prepared watercourse.

mod bounded;
mod dispatch;
mod observe;
pub(crate) mod refinement;
mod state;
pub(crate) mod trajectory;
mod validation;

use crate::{
    BoundScope, Controls, Error, Limit, LimitOutcome, ObjectiveBound, ObjectiveComponents,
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
    /// What the next solve starts from.
    plan: Option<state::Plan>,
}

impl<'a> SchedulingProblem<'a> {
    /// Validate inputs and prepare the network and time partitions.
    pub fn new(case: &'a ScheduleCase) -> Result<Self, Error> {
        Ok(Self {
            problem: PreparedProblem::new(case)?,
            plan: None,
        })
    }

    /// Like `new`, but the problem owns its case.
    pub fn from_owned(case: ScheduleCase) -> Result<Self, Error> {
        Ok(Self {
            problem: PreparedProblem::prepare(Cow::Owned(case))?,
            plan: None,
        })
    }

    /// Current input data, including any executed history.
    pub fn case(&self) -> &ScheduleCase {
        self.problem.case()
    }

    /// Optimize the current inputs, starting from any compatible saved
    /// controls. The report holds the best verified schedule, any upper bound
    /// on the time steps of the case, and the timed search steps.
    ///
    /// When `options.max_relative_gap` is `Some(gap)`, remaining time tightens
    /// the bound and only a verified schedule whose finite bound meets `gap` is
    /// saved on the session. When `None`, the best verified schedule is saved.
    ///
    /// The bound holds for the time steps of the case, and the gap compares it
    /// with the schedule's controls on the same steps. The schedule itself can
    /// need finer ones. See [`ObjectiveBound::value_on_case_steps`]. All steps
    /// share the cooperative time limit in `options`.
    pub fn solve(&mut self, options: &SolveOptions) -> Result<SolveReport, Error> {
        let report = self.problem.solve_case(self.start(), options)?;
        if let Some(schedule) = &report.schedule {
            let save = match options.max_relative_gap {
                Some(gap) => report.bound.as_ref().is_some_and(|b| b.relative_gap <= gap),
                None => true,
            };
            if save {
                self.plan = Some(state::Plan::Verified {
                    controls: schedule.controls()?,
                    schedule: Box::new(schedule.clone()),
                    accuracy: options.time_accuracy.clone(),
                });
            }
        }
        Ok(report)
    }

    fn start(&self) -> Option<solve::Start<'_>> {
        let plan = self.plan.as_ref()?;
        Some((plan.controls(), plan.time()))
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

    /// Reconstruct the controls of a schedule on its own time steps, and replay them
    /// on finer ones. [`Schedule::is_verified`] of the result covers both.
    pub fn verify(&self, schedule: &Schedule, accuracy: &TimeAccuracy) -> Result<Schedule, Error> {
        let controls = self.problem.held_controls(schedule)?;
        self.problem.verify(&controls, &schedule.time, accuracy)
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
        let units = &self.problem.data.topology.plant_units;
        (limits.iter())
            .map(|l| observe::observe(case, units, schedule, l))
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
