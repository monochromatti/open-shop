//! Common-grid reconstruction, continuous recovery and acceptance of bounded plans.
//! The integer model supplies an upper bound and candidate controls only.

use crate::{
    BoundScope, BoundedSchedule, Controls, Error, ObjectiveBound, PreparedProblem, Schedule,
    SolveOptions, TimeAccuracy,
    optimization::bound::{Search, relative_gap},
};
use std::time::{Duration, Instant};

/// Outcome of a case-wide search, independent of whether the requested gap was met.
#[derive(Debug)]
pub enum BoundedOutcome {
    /// Reconstructed on the bound grid and checked by finer replay.
    Verified(Box<BoundedSchedule>),
    /// No feasible value to compare with this numerical upper bound.
    /// This does not establish infeasibility.
    Unverified {
        upper_bound: f64,
        hydraulic_grid: Vec<f64>,
        transport_substeps: usize,
        /// Whether the relaxation supplied commands for physical recovery.
        controls_available: bool,
    },
}

/// Wall times since entering the bounded search, excluding case preparation.
#[derive(Debug, Default)]
pub struct BoundedTimings {
    /// Cumulative time constructing and solving relaxations, including tightening.
    pub bounding: Duration,
    /// Includes rechecking a saved schedule, when present.
    pub first_verified: Option<Duration>,
    pub elapsed: Duration,
}

/// A bounded search can produce a useful incumbent even outside the target.
#[derive(Debug)]
pub struct BoundedReport {
    pub outcome: BoundedOutcome,
    pub timings: BoundedTimings,
}

impl PreparedProblem<'_> {
    /// Bound the objective on a common refinement of the supplied schedule's
    /// hydraulic partitions. Reconstruct its controls on that common grid to
    /// establish the feasible value. The bound concerns this finite model,
    /// not a different local-grid model or the continuous-time problem.
    /// The time limit in seconds applies to the SCIP solve.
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
        let (problem, feasible) = self.bound_model(schedule)?;
        let relaxation =
            problem.solve_relaxation(Search::Bound(&feasible, scope), allowance, 0.)?;
        ObjectiveBound::new(&feasible, scope, &relaxation)
    }

    /// Improve a supplied feasible schedule from the global relaxation's
    /// unit decisions. The pressure equations are restored by dispatch and
    /// the accepted result must pass finer replay on the original model.
    /// The time allowance is shared by bounding and dispatch.
    pub fn improve_with_bound(
        &self,
        incumbent: &Schedule,
        scope: BoundScope,
        options: &SolveOptions,
    ) -> Result<BoundedSchedule, Error> {
        options.validate()?;
        let started = Instant::now();
        let (problem, mut best) = self.bound_model(incumbent)?;
        let (fine, error) = problem.validate_replay(&best, &options.time_accuracy)?;
        if !fine.validation.feasible || !error.converged() {
            return Err(Error::Input(
                "bounded improvement needs a schedule that passes finer replay".into(),
            ));
        }
        best.time_error = Some(error);
        let remaining = options.time_limit - started.elapsed().as_secs_f64();
        if remaining <= 0.01 {
            return Err(Error::Solver(
                "time allowance expired before solving the objective bound".into(),
            ));
        }
        let mut relaxation = problem.solve_relaxation(
            Search::Improve(&best, scope),
            Duration::from_secs_f64(remaining / 2.),
            0.,
        )?;
        let mut budget = options.clone();
        budget.time_limit -= started.elapsed().as_secs_f64();
        if let Some(controls) = relaxation.controls.take()
            && budget.time_limit > 0.01
            && let Ok(trial) = problem.refine(&controls, &budget)
            && trial.validation.feasible
            && let Ok(controls) = trial.controls()
            && let Some(mut physical) = problem.verified_dispatch(&controls, &options.time_accuracy)
            && physical.objective > best.objective
        {
            physical.solver_status = trial.solver_status;
            physical.iterations = trial.iterations;
            best = physical;
        }
        let bound = ObjectiveBound::new(&best, scope, &relaxation)?;
        Ok(BoundedSchedule {
            schedule: best,
            bound,
        })
    }

    /// Start from the case-wide model, without restricting switching times
    /// or excluding assignments based on a local dispatch failure.
    pub(crate) fn solve_bounded_case(
        &self,
        saved: Option<&Schedule>,
        options: &SolveOptions,
        max_relative_gap: f64,
        allowance: Duration,
        started: Instant,
        timings: &mut BoundedTimings,
    ) -> Result<BoundedOutcome, Error> {
        let accuracy = &options.time_accuracy;
        let (problem, mut incumbent) = if let Some(saved) = saved {
            let (problem, mut schedule) = self.bound_model(saved)?;
            let (fine, error) = problem.validate_replay(&schedule, accuracy)?;
            if !fine.validation.feasible || !error.converged() {
                return Err(Error::Solver(
                    "saved schedule failed common-grid replay".into(),
                ));
            }
            schedule.time_error = Some(error);
            timings
                .first_verified
                .get_or_insert_with(|| started.elapsed());
            (problem, Some(schedule))
        } else {
            (
                self.on_mesh(&self.mesh.grid, self.routing.transport_substeps)?,
                None,
            )
        };
        let clock = Instant::now();
        let search = match &incumbent {
            Some(plan) => Search::Improve(plan, BoundScope::Case),
            None => Search::Cold,
        };
        let mut relaxation = problem.solve_relaxation(search, allowance, max_relative_gap)?;
        timings.bounding += clock.elapsed();
        let controls_available = relaxation.controls.is_some();
        let remaining = || allowance.saturating_sub(clock.elapsed());
        // Use the same projection for an integral master point and for
        // an adaptive dispatch whose active limits shifted on this grid.
        // Projection is local. Only replay can accept the resulting flows.
        let recover = |controls: &Controls| {
            problem.verified_dispatch(controls, accuracy).or_else(|| {
                let time_limit = remaining().as_secs_f64();
                if saved.is_some() || time_limit <= 0.01 {
                    return None;
                }
                let budget = SolveOptions {
                    time_limit,
                    ..options.clone()
                };
                let projected = problem.project_flows(controls, &budget).ok()?;
                problem.verified_dispatch(&projected.controls().ok()?, accuracy)
            })
        };
        let meets_target =
            |s: &Schedule| relative_gap(relaxation.upper_bound, s.objective) <= max_relative_gap;
        if let Some(controls) = relaxation.controls.take() {
            if let Some(trial) = recover(&controls)
                && incumbent
                    .as_ref()
                    .is_none_or(|s| trial.objective > s.objective)
            {
                timings
                    .first_verified
                    .get_or_insert_with(|| started.elapsed());
                incumbent = Some(trial);
            }
            // The integer relaxation determines the discrete decisions.
            // Optimize continuous controls within that assignment, keeping
            // the dual bound over all assignments. A failed local solve
            // never justifies excluding the assignment.
            let mut budget = options.clone();
            budget.time_limit = remaining().as_secs_f64();
            if saved.is_none()
                && !incumbent.as_ref().is_some_and(meets_target)
                && budget.time_limit > 0.01
                && let Ok(trial) = problem.refine(&controls, &budget)
                && trial.validation.feasible
                && let Ok(refined) = trial.controls()
            {
                let changed_grid = trial.grid != problem.mesh.grid
                    || trial.transport_substeps != problem.routing.transport_substeps;
                if let Some(s) = recover(&refined) {
                    if incumbent.as_ref().is_none_or(|b| s.objective > b.objective) {
                        timings
                            .first_verified
                            .get_or_insert_with(|| started.elapsed());
                        incumbent = Some(s);
                    }
                } else if changed_grid && incumbent.is_none() && remaining().as_secs_f64() > 0.01 {
                    // Discard the old dual. Supplying the adaptive trajectory
                    // selects the saved-plan path, without another dispatch.
                    return self.solve_bounded_case(
                        Some(&trial),
                        options,
                        max_relative_gap,
                        remaining(),
                        started,
                        timings,
                    );
                }
            }
        }
        let Some(schedule) = incumbent else {
            return Ok(BoundedOutcome::Unverified {
                upper_bound: relaxation.upper_bound,
                hydraulic_grid: problem.mesh.grid.to_vec(),
                transport_substeps: problem.routing.transport_substeps,
                controls_available,
            });
        };
        // An integral master can still overestimate generation. With a
        // verified lower bound, resume bounding with the spatial model.
        if saved.is_none()
            && !meets_target(&schedule)
            && remaining().as_secs_f64() > 0.01
            && relaxation.coupled_upper_bound.is_none()
        {
            let tightening = Instant::now();
            let tighter = problem.solve_relaxation(
                Search::Tighten(&schedule, relaxation.upper_bound),
                remaining(),
                max_relative_gap,
            )?;
            timings.bounding += tightening.elapsed();
            if tighter.upper_bound < relaxation.upper_bound {
                relaxation = tighter;
            }
        }
        let bound = ObjectiveBound::new(&schedule, BoundScope::Case, &relaxation)?;
        Ok(BoundedOutcome::Verified(Box::new(BoundedSchedule {
            schedule,
            bound,
        })))
    }

    fn bound_model(&self, schedule: &Schedule) -> Result<(PreparedProblem<'_>, Schedule), Error> {
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        let problem = self.on_mesh(&schedule.grid, schedule.transport_substeps)?;
        let feasible = problem.reconstruct(&schedule.controls()?)?;
        if !feasible.validation.feasible || !feasible.objective.is_finite() {
            return Err(Error::Input(
                "objective bounds require a feasible schedule at the stated resolution".into(),
            ));
        }
        Ok((problem, feasible))
    }

    /// Accept only controls that pass reconstruction and independent step doubling.
    fn verified_dispatch(&self, controls: &Controls, accuracy: &TimeAccuracy) -> Option<Schedule> {
        let mut trial = self.reconstruct(controls).ok()?;
        if !trial.validation.feasible {
            return None;
        }
        let (fine, error) = self.validate_replay(&trial, accuracy).ok()?;
        if !fine.validation.feasible || !error.converged() {
            return None;
        }
        trial.time_error = Some(error);
        Some(trial)
    }
}
