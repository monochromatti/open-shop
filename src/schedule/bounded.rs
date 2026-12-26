//! Common-grid reconstruction, continuous recovery and acceptance of bounded plans.
//! The integer model supplies an upper bound and candidate controls only.

use super::solve::Trace;
use crate::optimization::{bound::Candidate, start::StartingPoint};
use crate::{
    BoundScope, BoundedSchedule, Controls, Error, ObjectiveBound, PreparedProblem, Schedule,
    SolveOptions, TimeAccuracy,
    deadline::Deadline,
    optimization::bound::{Relaxation, Search, relative_gap},
};
use std::sync::{
    Mutex,
    atomic::{AtomicBool, Ordering},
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
    },
}

/// Times since entering the bounded search, excluding case preparation.
/// Several plans are dispatched at once, beside the search. The times of
/// reconstruction, replay and dispatch are sums over them.
#[derive(Debug, Default)]
pub struct BoundedTimings {
    /// Wall time constructing and solving relaxations, including tightening.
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
    /// establish its value. The bound concerns this finite model,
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
        let (problem, feasible) = self.bound_model(
            schedule,
            &schedule.grid,
            schedule.transport_substeps,
            Deadline::default(),
        )?;
        let deadline = Deadline::after(Instant::now(), allowance.as_secs_f64());
        let relaxation =
            problem.solve_relaxation(Search::Bound(&feasible, scope), deadline, 0., &|_| None)?;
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
        let known =
            self.verify_bound_model(incumbent, &options.time_accuracy, deadline, &mut timings)?;
        deadline.check()?;
        let (_, schedule, relaxation) =
            self.improve(known, scope, options, 0., started, &mut timings)?;
        let bound = ObjectiveBound::new(&schedule, scope, &relaxation)?;
        Ok(BoundedSchedule { schedule, bound })
    }

    /// Search for better plans than a verified one. A bound holds only for
    /// the time steps it was computed on, and a better plan can need finer
    /// ones. The search then starts again from that plan and its steps. Each
    /// start raises the verified income, so there are finitely many.
    fn improve<'p>(
        &'p self,
        (mut problem, mut best): (PreparedProblem<'p>, Schedule),
        scope: BoundScope,
        options: &SolveOptions,
        max_relative_gap: f64,
        started: Instant,
        timings: &mut BoundedTimings,
    ) -> Result<(PreparedProblem<'p>, Schedule, Relaxation), Error> {
        let deadline = Deadline::after(started, options.time_limit);
        let mut bounded = None;
        loop {
            let search = Search::Improve(&best, scope);
            let (relaxation, found, finer) =
                problem.search_plans(search, options, max_relative_gap, started, timings);
            best = found.unwrap_or(best);
            // Without a bound on the finer steps, the last ones count.
            let next = finer.and_then(|plan| {
                self.verify_bound_model(&plan, &options.time_accuracy, deadline, timings)
                    .ok()
            });
            match (relaxation, next) {
                (Ok(relaxation), Some(next)) => {
                    bounded = Some((problem, best, relaxation));
                    (problem, best) = next;
                }
                (Err(_), Some(next)) => (problem, best) = next,
                (Ok(relaxation), None) => return Ok((problem, best, relaxation)),
                (Err(error), None) => return bounded.ok_or(error),
            }
        }
    }

    /// Search the plans of the case on this grid, with each one dispatched
    /// and replayed. Returns the bound, the best schedule verified on this
    /// grid if it improves the known one, and one that needs finer steps if
    /// it is better still. Such a schedule ends the search.
    fn search_plans(
        &self,
        search: Search<'_>,
        options: &SolveOptions,
        max_relative_gap: f64,
        started: Instant,
        timings: &mut BoundedTimings,
    ) -> (
        Result<Relaxation, Error>,
        Option<Schedule>,
        Option<Schedule>,
    ) {
        let deadline = Deadline::after(started, options.time_limit);
        let superseded = AtomicBool::new(false);
        let deadline = deadline.or(&superseded);
        let accuracy = &options.time_accuracy;
        let known = search.value().unwrap_or(f64::NEG_INFINITY);
        // The time steps resolve no smaller improvement.
        let resolution = max_relative_gap.max(accuracy.relative_objective);
        let clock = Instant::now();
        // The search values plans on this grid, on other threads.
        let shared = Mutex::new((&mut *timings, None::<Schedule>, None::<Schedule>));
        let dispatch = |candidate: &Candidate| -> Option<f64> {
            let controls = &candidate.controls;
            let mut value: Option<f64> = None;
            let mut consider = |c: &Controls| {
                let mut times = BoundedTimings::default();
                let verified = self.verified_dispatch(c, accuracy, deadline, &mut times);
                let checking = times.reconstruction + times.replay;
                let (timings, best, _) = &mut *shared.lock().unwrap();
                timings.reconstruction += times.reconstruction;
                timings.replay += times.replay;
                if let Some(s) = verified {
                    timings
                        .first_verified
                        .get_or_insert_with(|| started.elapsed());
                    value = Some(value.map_or(s.objective, |v| v.max(s.objective)));
                    if s.objective > best.as_ref().map_or(known, |b| b.objective) {
                        *best = Some(s);
                    }
                }
                checking
            };
            let mut budget = options.clone();
            budget.time_limit = deadline.remaining();
            consider(controls);
            if budget.time_limit <= 0.01 {
                return value;
            }
            let clock = Instant::now();
            let mut checking = Duration::ZERO;
            // Dispatch may refine the steps. The bound concerns this grid, so
            // only the value of the controls on it counts.
            let trial = self.refine_until(
                controls,
                Some(&candidate.plan),
                &budget,
                deadline,
                &mut |plan| {
                    if let Ok(c) = plan.controls() {
                        checking += consider(&c);
                    }
                },
            );
            let plan = trial.ok().filter(|plan| plan.validation.feasible);
            if let Some(refined) = plan.as_ref().and_then(|plan| plan.controls().ok()) {
                checking += consider(&refined);
            }
            let (timings, best, finer) = &mut *shared.lock().unwrap();
            timings.dispatch += clock.elapsed().saturating_sub(checking);
            // If the plan is better on finer steps by more than the gap, this
            // grid cannot reach the gap.
            let best = best.as_ref().map_or(known, |b| b.objective);
            if finer.is_none()
                && let Some(plan) = plan.filter(|p| relative_gap(p.objective, best) > resolution)
                && let Ok((_, plan)) = self.verify_bound_model(&plan, accuracy, deadline, timings)
                && relative_gap(plan.objective, best) > resolution
            {
                *finer = Some(plan);
                superseded.store(true, Ordering::Relaxed);
            }
            value
        };
        let relaxation = self.solve_relaxation(search, deadline, max_relative_gap, &dispatch);
        let (_, found, finer) = shared.into_inner().unwrap();
        timings.bounding += clock.elapsed();
        (relaxation, found, finer)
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
        let accuracy = &options.time_accuracy;
        // A bound holds only for the time steps it was computed on. A plan can
        // need finer steps than the case, so find one before bounding.
        let initial = if let Some(saved) = saved {
            Some(self.verify_bound_model(saved, accuracy, deadline, timings)?)
        } else if self.can_plan_water() {
            self.water_incumbent(options, started, timings)
        } else {
            None
        };
        let known = if let Some(initial) = initial {
            initial
        } else {
            let clock = Instant::now();
            let mut trace = Trace::new(started);
            let (relaxation, plan) =
                self.search_plans_adaptively(Search::First, options, &mut trace, deadline);
            timings.dispatch += clock.elapsed();
            // A plan that breaks a limit on the common steps is not verified.
            let verified = plan.and_then(|plan| {
                self.verify_bound_model(&plan, accuracy, deadline, timings)
                    .ok()
            });
            let Some(verified) = verified else {
                return Ok(BoundedOutcome::Unverified {
                    upper_bound: relaxation?.upper_bound,
                    hydraulic_grid: self.mesh.grid.to_vec(),
                    transport_substeps: self.routing.transport_substeps,
                });
            };
            verified
        };
        timings
            .first_verified
            .get_or_insert_with(|| started.elapsed());
        let (problem, schedule, mut relaxation) = self.improve(
            known,
            BoundScope::Case,
            options,
            max_relative_gap,
            started,
            timings,
        )?;
        let on_bound_grid = |s: &Schedule| {
            s.grid == problem.mesh.grid
                && s.transport_substeps == problem.routing.transport_substeps
        };
        let meets_target = |s: &Schedule| {
            on_bound_grid(s)
                && relative_gap(relaxation.upper_bound, s.objective) <= max_relative_gap
        };
        // An integral master can still overestimate generation. With a
        // verified lower bound, resume bounding with the spatial model.
        if !meets_target(&schedule)
            && deadline.remaining() > 0.01
            && relaxation.coupled_upper_bound.is_none()
        {
            let tightening = Instant::now();
            let tighter = problem.solve_relaxation(
                Search::Tighten(&schedule, relaxation.upper_bound),
                deadline,
                max_relative_gap,
                &|_| None,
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
        let n = self.case().intervals();
        let grid = &self.case().grid;
        let span = problem.routing.paths.longest_delay;
        let mut required = Vec::new();
        for row in &self.data.operating.units {
            for (j, pair) in row.windows(2).enumerate() {
                let states = pair[0].forced.zip(pair[1].forced);
                if states.is_none_or(|(before, after)| before == after) {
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

    /// The model on common time steps, and `schedule` there. Merging the steps
    /// of separate hydraulic systems moves the levels slightly, so a schedule
    /// at a limit can exceed it by a little more than replay accepts. It must
    /// keep its limits on its own steps.
    fn bound_model(
        &self,
        schedule: &Schedule,
        grid: &[f64],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<(PreparedProblem<'_>, Schedule), Error> {
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        let problem = self.on_mesh_before(grid, transport_substeps, deadline)?;
        let controls = schedule.controls()?;
        let common = problem.reconstruct_before(&controls, deadline)?;
        let kept = common.validation.feasible
            || self
                .on_time_before(&schedule.time, schedule.transport_substeps, deadline)?
                .reconstruct_before(&controls, deadline)?
                .validation
                .feasible;
        if !kept || !common.objective.is_finite() {
            return Err(Error::Input(
                "objective bounds require a feasible schedule at the stated resolution".into(),
            ));
        }
        Ok((problem, common))
    }

    /// Dispatch the same on/off states and gate positions again from a
    /// schedule that exceeds a limit on these time steps.
    fn return_to_limits(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
        timings: &mut BoundedTimings,
    ) -> Result<Schedule, Error> {
        deadline.check()?;
        let clock = Instant::now();
        let options = SolveOptions {
            time_limit: deadline.remaining(),
            time_accuracy: accuracy.clone(),
            ..Default::default()
        };
        let decisions = StartingPoint::from_schedule(self, schedule)?.controls;
        let controls = schedule.controls()?;
        // The first schedule that passes every check will do.
        let done = AtomicBool::new(false);
        let mut first = None;
        let result = self.refine_until(
            &controls,
            Some(&decisions),
            &options,
            deadline.or(&done),
            &mut |plan| {
                first.get_or_insert_with(|| plan.clone());
                done.store(true, Ordering::Relaxed);
            },
        );
        timings.dispatch += clock.elapsed();
        first.map_or(result, Ok).and_then(|plan| {
            let kept = plan.validation.feasible;
            kept.then_some(plan).ok_or_else(|| {
                Error::NoSolution("the schedule exceeds a limit on common time steps".into())
            })
        })
    }

    /// The model on common time steps that resolve the controls of `plan`,
    /// and its schedule there. Errors of separate hydraulic systems can add
    /// up on their common steps, which are then divided further. A plan that
    /// exceeds a limit there is dispatched again on those steps.
    fn verify_bound_model(
        &self,
        plan: &Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
        timings: &mut BoundedTimings,
    ) -> Result<(PreparedProblem<'_>, Schedule), Error> {
        let mut plan = plan.clone();
        let (mut grid, mut substeps) = (plan.grid.clone(), plan.transport_substeps);
        loop {
            let clock = Instant::now();
            let model = self.bound_model(&plan, &grid, substeps, deadline);
            timings.reconstruction += clock.elapsed();
            let (problem, mut schedule) = model?;
            if schedule.validation.feasible {
                let clock = Instant::now();
                let replay = problem.replay_before(&schedule, accuracy, deadline);
                timings.replay += clock.elapsed();
                let (fine, error, refinement) = replay?;
                if !error.converged() {
                    let finer = Some((&fine, &refinement));
                    let (grids, next) =
                        problem.next_time_partitions(&schedule, finer, accuracy, deadline)?;
                    (grid, substeps) = (self.common_grid(&grids), next);
                    plan = schedule;
                    continue;
                }
                if fine.validation.feasible {
                    schedule.time_error = Some(error);
                    return Ok((problem, schedule));
                }
            }
            plan = problem.return_to_limits(&schedule, accuracy, deadline, timings)?;
            (grid, substeps) = (plan.grid.clone(), plan.transport_substeps);
        }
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
