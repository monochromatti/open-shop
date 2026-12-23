//! Common-grid reconstruction, continuous recovery and acceptance of bounded plans.
//! The integer model supplies an upper bound and candidate controls only.

use crate::optimization::bound::Purpose;
use crate::{
    BoundScope, BoundedSchedule, Controls, Error, ObjectiveBound, PreparedProblem, Schedule,
    SolveOptions, TimeAccuracy,
    deadline::Deadline,
    optimization::bound::{Search, relative_gap},
};
use std::sync::Mutex;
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
    /// Candidate water planning and local replay with unaveraged transport.
    pub water_planning: Duration,
    /// Preparing the common grid and reconstructing physical operating states on it.
    pub reconstruction: Duration,
    /// Independent finer replay of candidates on the common grid.
    pub replay: Duration,
    /// Adaptive continuous recovery, including its own reconstruction and replay.
    pub dispatch: Duration,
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
    /// The bounding allowance in seconds covers the linear and spatial solves.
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
        let (problem, feasible) = self.bound_model(schedule, Deadline::default())?;
        let relaxation =
            problem
                .solve_relaxation(Search::Bound(&feasible, scope), allowance, 0., &|_, _| None)?;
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
        let deadline = Deadline::after(started, options.time_limit);
        let mut timings = BoundedTimings::default();
        let (problem, mut best) =
            self.verify_bound_model(incumbent, &options.time_accuracy, deadline, &mut timings)?;
        let remaining = options.time_limit - started.elapsed().as_secs_f64();
        if remaining <= 0.01 {
            return Err(Error::TimeLimit);
        }
        let mut relaxation = problem.solve_relaxation(
            Search::Improve(&best, scope),
            Duration::from_secs_f64(remaining / 2.),
            0.,
            &|_, _| None,
        )?;
        let mut budget = options.clone();
        budget.time_limit -= started.elapsed().as_secs_f64();
        if let Some(controls) = relaxation.controls.take()
            && budget.time_limit > 0.01
            && let Ok(trial) = problem.refine(&controls, &budget)
            && trial.validation.feasible
            && let Ok(controls) = trial.controls()
            && let Some(mut physical) =
                problem.verified_dispatch(&controls, &options.time_accuracy, deadline, &mut timings)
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
        started: Instant,
        timings: &mut BoundedTimings,
    ) -> Result<BoundedOutcome, Error> {
        let deadline = Deadline::after(started, options.time_limit);
        let allowance = Duration::from_secs_f64(options.time_limit);
        let remaining = || allowance.saturating_sub(started.elapsed());
        let accuracy = &options.time_accuracy;
        let initial = if let Some(saved) = saved {
            Some(self.verify_bound_model(saved, accuracy, deadline, timings)?)
        } else if self.can_plan_water() {
            self.water_incumbent(options, started, timings)
        } else {
            None
        };
        let (problem, mut incumbent) = if let Some((problem, schedule)) = initial {
            (problem, Some(schedule))
        } else {
            let clock = Instant::now();
            let problem =
                self.on_mesh_before(&self.mesh.grid, self.routing.transport_substeps, deadline)?;
            timings.reconstruction += clock.elapsed();
            (problem, None)
        };
        if incumbent.is_some() {
            timings
                .first_verified
                .get_or_insert_with(|| started.elapsed());
        }
        let clock = Instant::now();
        let search = match &incumbent {
            Some(plan) => Search::Improve(plan, BoundScope::Case),
            None => Search::Cold,
        };
        let cold = incumbent.is_none();
        let before = timings.reconstruction + timings.replay + timings.dispatch;
        // The search values every plan on the bound grid, on another thread.
        let shared = Mutex::new((&mut *timings, None::<Schedule>, None::<Schedule>));
        let dispatch = |controls: &Controls, purpose: Purpose| -> Option<f64> {
            let (times, best, adaptive) = &mut *shared.lock().unwrap();
            let mut value: Option<f64> = None;
            let mut consider = |c: &Controls, times: &mut BoundedTimings| {
                if let Some(s) = problem.verified_dispatch(c, accuracy, deadline, times) {
                    times
                        .first_verified
                        .get_or_insert_with(|| started.elapsed());
                    value = Some(value.map_or(s.objective, |v| v.max(s.objective)));
                    if best.as_ref().is_none_or(|b| s.objective > b.objective) {
                        *best = Some(s);
                    }
                }
            };
            let mut budget = options.clone();
            budget.time_limit = remaining().as_secs_f64();
            consider(controls, times);
            if budget.time_limit <= 0.01 {
                return value;
            }
            let clock = Instant::now();
            let before = times.reconstruction + times.replay;
            // A dispatch on a refined partition has no objective comparable
            // with this bound. Only its projection onto the bound grid counts.
            let trial = problem.refine_until(controls, &budget, &mut |plan| {
                if let Ok(c) = plan.controls() {
                    consider(&c, times);
                }
                purpose == Purpose::Secure && plan.validation.feasible
            });
            if let Ok(plan) = trial
                && plan.validation.feasible
            {
                if let Ok(refined) = plan.controls() {
                    consider(&refined, times);
                }
                if !(plan.grid == problem.mesh.grid
                    && plan.transport_substeps == problem.routing.transport_substeps)
                    && adaptive
                        .as_ref()
                        .is_none_or(|a| plan.objective > a.objective)
                {
                    *adaptive = Some(plan);
                }
            }
            let verification = times.reconstruction + times.replay - before;
            times.dispatch += clock.elapsed().saturating_sub(verification);
            value
        };
        let relaxation = problem.solve_relaxation(search, remaining(), max_relative_gap, &dispatch);
        let (_, found, adaptive) = shared.into_inner().unwrap();
        incumbent = incumbent.or(found);
        let dispatching = timings.reconstruction + timings.replay + timings.dispatch - before;
        timings.bounding += clock.elapsed().saturating_sub(dispatching);
        if incumbent.is_none()
            && let Some(trial) = adaptive
            && remaining().as_secs_f64() > 0.01
        {
            // Try a fresh bound on the adaptive plan's common grid.
            // Keep the old dual on its own grid if that search fails.
            match self.solve_bounded_case(Some(&trial), options, max_relative_gap, started, timings)
            {
                Ok(outcome) => return Ok(outcome),
                Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => {}
                Err(error) => return Err(error),
            }
        }
        let mut relaxation = relaxation?;
        let controls_available = relaxation.controls.is_some();
        let on_bound_grid = |s: &Schedule| {
            s.grid == problem.mesh.grid
                && s.transport_substeps == problem.routing.transport_substeps
        };
        let meets_target = |s: &Schedule| {
            on_bound_grid(s)
                && relative_gap(relaxation.upper_bound, s.objective) <= max_relative_gap
        };
        if let Some(controls) = relaxation.controls.take() {
            // The integer search, adaptive dispatch and final replay all submit
            // controls to the same physical test on the bound grid.
            let mut consider = |c: &Controls, times: &mut BoundedTimings| {
                if let Some(s) = problem.verified_dispatch(c, accuracy, deadline, times)
                    && incumbent.as_ref().is_none_or(|b| s.objective > b.objective)
                {
                    times
                        .first_verified
                        .get_or_insert_with(|| started.elapsed());
                    incumbent = Some(s);
                }
                incumbent.as_ref().is_some_and(meets_target)
            };
            let mut reached = consider(&controls, timings);
            let mut budget = options.clone();
            budget.time_limit = remaining().as_secs_f64();
            if saved.is_none() && !reached && budget.time_limit > 0.01 {
                let clock = Instant::now();
                let before = timings.reconstruction + timings.replay;
                // A dispatch on a refined partition may already meet the gap
                // after projection. Never compare its own objective to this dual.
                let trial = problem.refine_until(&controls, &budget, &mut |plan| {
                    if on_bound_grid(plan) {
                        return meets_target(plan);
                    }
                    reached = plan.controls().is_ok_and(|c| consider(&c, timings));
                    reached
                });
                let verification = timings.reconstruction + timings.replay - before;
                timings.dispatch += clock.elapsed().saturating_sub(verification);
                let trial = trial.ok().filter(|s| !reached && s.validation.feasible);
                if let Some(plan) = &trial
                    && let Ok(refined) = plan.controls()
                {
                    consider(&refined, timings);
                }
                if let Some(trial) = trial
                    && !on_bound_grid(&trial)
                    && incumbent.is_none()
                    && remaining().as_secs_f64() > 0.01
                {
                    // Try a fresh bound on the adaptive plan's common grid.
                    // Keep the old dual on its own grid if that search fails.
                    match self.solve_bounded_case(
                        Some(&trial),
                        options,
                        max_relative_gap,
                        started,
                        timings,
                    ) {
                        Ok(outcome) => return Ok(outcome),
                        Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => {
                        }
                        Err(error) => return Err(error),
                    }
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
        if cold
            && !meets_target(&schedule)
            && remaining().as_secs_f64() > 0.01
            && relaxation.coupled_upper_bound.is_none()
        {
            let tightening = Instant::now();
            let tighter = problem.solve_relaxation(
                Search::Tighten(&schedule, relaxation.upper_bound),
                remaining(),
                max_relative_gap,
                &|_, _| None,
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

    pub(super) fn can_plan_water(&self) -> bool {
        self.routing.has_dispersion
            && self.routing.transfers.is_empty()
            && self.data.topology.unit_outfalls.iter().any(Option::is_some)
            && self.gates_follow_withdrawals()
    }

    /// Progressively release equalities between adjacent outfall commands.
    /// Neither the partition nor an unsuccessful solve restricts the bound.
    pub(super) fn water_incumbent(
        &self,
        options: &SolveOptions,
        started: Instant,
        timings: &mut BoundedTimings,
    ) -> Option<(PreparedProblem<'_>, Schedule)> {
        let recovery_seconds = options.time_limit * 0.5;
        let recovery = Deadline::after(started, recovery_seconds);
        let problem = self.on_mesh_before(&self.mesh.grid, 1, recovery).ok()?;
        let n = self.case().prices.len();
        let grid = &self.case().grid;
        let span = problem.routing.paths.longest_delay;
        let mut required = Vec::new();
        for row in self.case().commitment.values() {
            for (j, state) in row.windows(2).enumerate() {
                if state[0] == state[1] {
                    continue;
                }
                let t = grid[j + 1];
                let a = grid.partition_point(|&s| s < t - span);
                let b = grid.partition_point(|&s| s <= t + span);
                required.extend(a..b);
            }
        }
        let mut best: Option<(PreparedProblem<'_>, Schedule)> = None;
        let mut warm = None;
        let levels: Vec<_> = [1, 2, 8, 32]
            .into_iter()
            .filter(|&p| p < n)
            .chain([n])
            .collect();
        for (i, &parts) in levels.iter().enumerate() {
            let left = recovery_seconds - started.elapsed().as_secs_f64();
            if left <= 0.01 {
                break;
            }
            let now = Instant::now();
            // Give the first coarse plan room to finish, but keep time for
            // another partition and independent replay.
            let slice = if i + 1 == levels.len() {
                left
            } else {
                left * 0.5
            };
            // Finish checking the first water plan before spending more on
            // larger partitions. Once there is an incumbent, cap each
            // optional improvement's replay as well as its integer solve.
            let trial = if best.is_none() {
                recovery
            } else {
                Deadline::after(now, slice)
            };
            let mut cuts: Vec<_> = (0..=parts)
                .map(|k| k * n / parts)
                .chain(required.iter().copied())
                .collect();
            cuts.sort_unstable();
            cuts.dedup();
            let candidate = problem
                .water_candidate(&cuts, warm.as_ref(), slice * 0.5)
                .ok()
                .flatten()
                .and_then(|controls| {
                    let result = problem.reconstruct_before(&controls, trial).ok()?;
                    if !result.validation.feasible {
                        return None;
                    }
                    problem
                        .integrate_controls(
                            result,
                            &controls,
                            &options.time_accuracy,
                            trial,
                            super::refinement::ReplayMode::UntilViolation,
                        )
                        .ok()
                });
            timings.water_planning += now.elapsed();
            if let Some(schedule) = candidate.filter(|s| {
                s.validation.feasible && s.time_error.as_ref().is_some_and(|e| e.converged())
            }) && let Ok((p, verified)) =
                self.verify_bound_model(&schedule, &options.time_accuracy, trial, timings)
            {
                timings
                    .first_verified
                    .get_or_insert_with(|| started.elapsed());
                if best
                    .as_ref()
                    .is_none_or(|(_, old)| verified.objective > old.objective)
                {
                    warm = verified.controls().ok();
                    best = Some((p, verified));
                }
            }
        }
        best
    }

    fn bound_model(
        &self,
        schedule: &Schedule,
        deadline: Deadline,
    ) -> Result<(PreparedProblem<'_>, Schedule), Error> {
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        let problem = self.on_mesh_before(&schedule.grid, schedule.transport_substeps, deadline)?;
        let feasible = problem.reconstruct_before(&schedule.controls()?, deadline)?;
        if !feasible.validation.feasible || !feasible.objective.is_finite() {
            return Err(Error::Input(
                "objective bounds require a feasible schedule at the stated resolution".into(),
            ));
        }
        Ok((problem, feasible))
    }

    fn verify_bound_model(
        &self,
        plan: &Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
        timings: &mut BoundedTimings,
    ) -> Result<(PreparedProblem<'_>, Schedule), Error> {
        let clock = Instant::now();
        let model = self.bound_model(plan, deadline);
        timings.reconstruction += clock.elapsed();
        let (problem, schedule) = model?;
        let verified = problem.verify_replay(schedule, accuracy, deadline, timings)?;
        Ok((problem, verified))
    }

    /// Accept only controls that pass reconstruction and independent step doubling.
    fn verified_dispatch(
        &self,
        controls: &Controls,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
        timings: &mut BoundedTimings,
    ) -> Option<Schedule> {
        let clock = Instant::now();
        let trial = self.reconstruct_before(controls, deadline);
        timings.reconstruction += clock.elapsed();
        let trial = trial.ok()?;
        if !trial.validation.feasible {
            return None;
        }
        self.verify_replay(trial, accuracy, deadline, timings).ok()
    }

    fn verify_replay(
        &self,
        mut schedule: Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
        timings: &mut BoundedTimings,
    ) -> Result<Schedule, Error> {
        let clock = Instant::now();
        let replay = self.replay_before(&schedule, accuracy, deadline);
        timings.replay += clock.elapsed();
        let (fine, error, _) = replay?;
        if !fine.validation.feasible || !error.converged() {
            return Err(Error::Input("schedule failed common-grid replay".into()));
        }
        schedule.time_error = Some(error);
        Ok(schedule)
    }
}
