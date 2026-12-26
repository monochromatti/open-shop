//! Common-grid reconstruction, continuous recovery and acceptance of bounded plans.
//! The integer model supplies an upper bound and candidate controls only.

use super::solve::Trace;
use crate::optimization::bound::Candidate;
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

/// A model and a schedule verified on its time steps.
type Verified<'a> = (PreparedProblem<'a>, Schedule);

impl<'a> PreparedProblem<'a> {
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
        let (problem, feasible) = self.bound_model(
            schedule,
            &schedule.grid,
            schedule.transport_substeps,
            Deadline::default(),
        )?;
        let deadline = Deadline::after(Instant::now(), allowance.as_secs_f64());
        let relaxation =
            problem.solve_relaxation(Search::Bound(&feasible, scope), deadline, 0., &|_| None)?;
        ObjectiveBound::new(&problem, &feasible, scope, &relaxation)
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
        let (model, schedule, relaxation) =
            Self::improve(known, scope, options, 0., started, &mut timings)?;
        let bound = ObjectiveBound::new(&model, &schedule, scope, &relaxation)?;
        Ok(BoundedSchedule { schedule, bound })
    }

    /// Search for better plans than a verified one. A bound holds only for
    /// the time steps it was computed on, and a better plan can need finer
    /// ones. The search then starts again from that plan and its steps. Each
    /// start raises the verified income, so there are finitely many. If time
    /// runs out before the finer steps have a bound, the last bound is returned
    /// with the model it holds for.
    fn improve(
        (mut problem, mut best): Verified<'a>,
        scope: BoundScope,
        options: &SolveOptions,
        max_relative_gap: f64,
        started: Instant,
        timings: &mut BoundedTimings,
    ) -> Result<(Self, Schedule, Relaxation), Error> {
        let mut bounded = None;
        loop {
            let search = Search::Improve(&best, scope);
            let (relaxation, found, finer) =
                problem.search_plans(search, options, max_relative_gap, started, timings);
            best = found.unwrap_or(best);
            match (relaxation, finer) {
                (Ok(relaxation), Some(finer)) => {
                    bounded = Some((problem, best, relaxation));
                    (problem, best) = finer;
                }
                (Err(_), Some(finer)) => (problem, best) = finer,
                (Ok(relaxation), None) => return Ok((problem, best, relaxation)),
                (Err(error), None) => {
                    let (model, plan, relaxation): (Self, Schedule, Relaxation) =
                        bounded.ok_or(error)?;
                    // A bound of other steps can be below a better schedule.
                    let better =
                        best.objective > plan.objective && best.objective <= relaxation.upper_bound;
                    return Ok((model, if better { best } else { plan }, relaxation));
                }
            }
        }
    }

    /// Search the plans of the case on this grid, with each one dispatched
    /// and replayed. Returns the bound, the best schedule verified on this
    /// grid if it improves the known one, and one with its finer steps if it
    /// needs them and is better still. Such a schedule ends the search.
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
        Option<Verified<'a>>,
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
        let shared = Mutex::new((&mut *timings, None::<Schedule>, None::<Verified>));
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
                && let Ok(verified) = self.settle_on_common_steps(&plan, options, deadline, timings)
                && relative_gap(verified.1.objective, best) > resolution
            {
                *finer = Some(verified);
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
                self.settle_on_common_steps(&plan, options, deadline, timings)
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
        let (problem, schedule, mut relaxation) = Self::improve(
            known,
            BoundScope::Case,
            options,
            max_relative_gap,
            started,
            timings,
        )?;
        // An integral master can still overestimate generation. With a
        // verified lower bound, resume bounding with the spatial model.
        let gap = relative_gap(relaxation.upper_bound, schedule.objective);
        let on_bound_grid = schedule.grid == problem.mesh.grid
            && schedule.transport_substeps == problem.routing.transport_substeps;
        if on_bound_grid
            && gap > max_relative_gap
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
        let bound = ObjectiveBound::new(&problem, &schedule, BoundScope::Case, &relaxation)?;
        Ok(BoundedOutcome::Verified(Box::new(BoundedSchedule {
            schedule,
            bound,
        })))
    }

    fn bound_model(
        &self,
        schedule: &Schedule,
        grid: &[f64],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Verified<'a>, Error> {
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        let problem = self.on_mesh_before(grid, transport_substeps, deadline)?;
        let feasible = problem.reconstruct_before(&schedule.controls()?, deadline)?;
        if !feasible.validation.feasible || !feasible.objective.is_finite() {
            return Err(Error::Input(
                "objective bounds require a feasible schedule at the stated resolution".into(),
            ));
        }
        Ok((problem, feasible))
    }

    /// The model on common time steps that resolve the controls of `plan`,
    /// and its schedule there. Errors of separate hydraulic systems can add
    /// up on their common steps, which are then divided further.
    fn verify_bound_model(
        &self,
        plan: &Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
        timings: &mut BoundedTimings,
    ) -> Result<Verified<'a>, Error> {
        let (mut grid, mut substeps) = (plan.grid.clone(), plan.transport_substeps);
        loop {
            let clock = Instant::now();
            let model = self.bound_model(plan, &grid, substeps, deadline);
            timings.reconstruction += clock.elapsed();
            let (problem, mut schedule) = model?;
            let clock = Instant::now();
            let replay = problem.replay_before(&schedule, accuracy, deadline);
            timings.replay += clock.elapsed();
            let (fine, error, refinement) = replay?;
            if error.converged() {
                if !fine.validation.feasible {
                    return Err(Error::Input("schedule failed common-grid replay".into()));
                }
                schedule.time_error = Some(error);
                return Ok((problem, schedule));
            }
            let finer = Some((&fine, &refinement));
            let (grids, next) =
                problem.next_time_partitions(&schedule, finer, accuracy, deadline)?;
            (grid, substeps) = (self.common_grid(&grids), next);
        }
    }

    /// The same for a plan from dispatch, which kept its limits on the steps
    /// of the separate hydraulic systems. If their common steps show an excess,
    /// dispatch the plan again on these.
    fn settle_on_common_steps(
        &self,
        plan: &Schedule,
        options: &SolveOptions,
        deadline: Deadline,
        timings: &mut BoundedTimings,
    ) -> Result<Verified<'a>, Error> {
        let accuracy = &options.time_accuracy;
        let settled = self.verify_bound_model(plan, accuracy, deadline, timings);
        if settled.is_ok() || deadline.check().is_err() {
            return settled;
        }
        let clock = Instant::now();
        let common = self.on_mesh_before(&plan.grid, plan.transport_substeps, deadline)?;
        let start = Candidate::from_schedule(self, plan)?;
        let mut budget = options.clone();
        budget.time_limit = deadline.remaining();
        // The first verified schedule will do. The search improves it.
        let (stop, mut first) = (AtomicBool::new(false), None);
        let last = common.refine_until(
            &start.controls,
            Some(&start.plan),
            &budget,
            deadline.or(&stop),
            &mut |schedule| {
                first.get_or_insert_with(|| schedule.clone());
                stop.store(true, Ordering::Relaxed);
            },
        );
        timings.dispatch += clock.elapsed();
        let plan = first.map_or(last, Ok)?;
        self.verify_bound_model(&plan, accuracy, deadline, timings)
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
