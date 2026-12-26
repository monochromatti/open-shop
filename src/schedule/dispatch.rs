//! Continuous dispatch with fixed discrete decisions, hydraulic restoration and replay.
use crate::numerics::accuracy::{HEAD, INCOME, PHYSICAL};
use crate::{
    Error, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    numerics::time_grid::{TimeDiscretization, bisect},
    operation::{data::OperatingData, points::OperatingPoints},
    optimization::{
        dispatch::{Dispatch, DispatchInitial, build_dispatch},
        nlp,
        start::{DiscreteControls, StartingPoint},
    },
};
use std::time::Instant;

use super::refinement::TimeRefinement;

/// What a dispatch of fixed on/off decisions is for.
#[derive(Clone, Copy, PartialEq)]
enum Purpose {
    /// To compare the decisions with others, as accurately as the time steps
    /// allow.
    Value,
    /// To find the best dispatch.
    Optimum,
}

impl PreparedProblem<'_> {
    /// Improve continuous dispatch from physical controls while holding unit
    /// commitments, river flow states and selectable tunnel positions fixed. A feasible supplied
    /// schedule is retained if refinement fails or reduces its revenue.
    /// This local refinement does not establish global optimality.
    pub(crate) fn refine(
        &self,
        controls: &crate::Controls,
        options: &SolveOptions,
    ) -> Result<Schedule, Error> {
        let deadline = Deadline::after(Instant::now(), options.time_limit);
        self.refine_until(controls, None, options, deadline, &mut |_| {})
    }

    /// Improve dispatch from physical controls. With a `plan`, its decisions
    /// stay fixed even if the controls need repair to reach them, and income is
    /// optimized only as far as the comparison with other plans needs.
    /// `found` receives each verified schedule.
    pub(super) fn refine_until(
        &self,
        controls: &crate::Controls,
        plan: Option<&DiscreteControls>,
        options: &SolveOptions,
        deadline: Deadline<'_>,
        found: &mut dyn FnMut(&Schedule),
    ) -> Result<Schedule, Error> {
        options.validate()?;
        let started = Instant::now();
        let purpose = if plan.is_some() {
            Purpose::Value
        } else {
            Purpose::Optimum
        };
        let physical = match self.reconstruct_before(controls, deadline) {
            Ok(s) => s,
            Err(Error::HydraulicStep { .. }) => {
                self.reconstruct_refining(
                    controls,
                    self.layout
                        .schedule_time(&self.data.topology)
                        .component_grids(),
                    self.routing.transport_substeps,
                    deadline,
                )?
                .1
            }
            // Commands of a relaxation need not have a physical state.
            Err(error)
                if let Some(plan) = plan
                    && (error.failed_attempt() || matches!(error, Error::Input(_))) =>
            {
                return self.dispatch_until(plan.clone(), None, options, purpose, deadline, found);
            }
            Err(error) => return Err(error),
        };
        // If replay exposes a limit violation, let dispatch change the flows.
        // Repeatedly subdividing a fixed water plan cannot repair an excursion.
        let mut physical = if physical.validation.feasible {
            self.integrate_controls(
                physical,
                controls,
                &options.time_accuracy,
                deadline.within(started, options.time_limit * 0.5),
                super::refinement::ReplayMode::UntilViolation,
            )?
        } else {
            physical
        };
        let start = StartingPoint::from_schedule(self, &physical)?;
        let mut budget = options.clone();
        budget.time_limit -= started.elapsed().as_secs_f64();
        if budget.time_limit <= 0.01 {
            physical.validation.feasible &=
                physical.time_error.as_ref().is_some_and(|e| e.converged());
            return Ok(physical);
        }
        let refined = self.dispatch_until(
            plan.unwrap_or(&start.controls).clone(),
            Some(&start),
            &budget,
            purpose,
            deadline,
            found,
        );
        let accepted = physical.validation.feasible
            && physical.time_error.as_ref().is_some_and(|e| e.converged());
        match refined {
            Ok(schedule)
                if accepted
                    && (!schedule.validation.feasible
                        || schedule.objective < physical.objective) =>
            {
                Ok(physical)
            }
            Err(error) if error.failed_replay() && accepted => Ok(physical),
            result => result,
        }
    }

    pub(super) fn dispatch(
        &self,
        controls: DiscreteControls,
        start: Option<&StartingPoint>,
        options: &SolveOptions,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        self.dispatch_until(
            controls,
            start,
            options,
            Purpose::Optimum,
            deadline,
            &mut |_| {},
        )
    }

    /// Optimize income repeatedly, each time from the last verified schedule and
    /// more accurately, as far as `purpose` needs.
    fn dispatch_until(
        &self,
        controls: DiscreteControls,
        start: Option<&StartingPoint>,
        options: &SolveOptions,
        purpose: Purpose,
        deadline: Deadline,
        found: &mut dyn FnMut(&Schedule),
    ) -> Result<Schedule, Error> {
        let started = Instant::now();
        // Start optimization on a smaller mesh by merging adjacent hydraulic
        // steps within each operating interval. Accuracy is established later
        // by the same independent refinement used for every schedule.
        let steps = start
            .filter(|p| {
                p.time != self.layout.schedule_time(&self.data.topology)
                    || p.transport_substeps != self.routing.transport_substeps
            })
            .map(|p| {
                let mut grids = p.time.component_grids();
                for grid in &mut grids {
                    let mesh = TimeDiscretization::new(&self.case().grid, grid)?;
                    *grid = mesh.coarsened_grid();
                }
                self.on_components_before(&grids, p.transport_substeps, deadline)
            })
            .transpose()?;
        let mut run = Improvement {
            case: self,
            controls,
            options,
            purpose,
            deadline,
            started,
            steps,
            limits: None,
            restricted: None,
            excess: f64::INFINITY,
            accuracy: options.time_accuracy.relative_objective,
            best: None,
        };
        match run.run(start, found) {
            Err(error) if error.failed_replay() && run.best.is_some() => Ok(run.best.unwrap()),
            outcome => outcome,
        }
    }

    pub(super) fn dispatch_on_grid(
        &self,
        controls: DiscreteControls,
        start: Option<&StartingPoint>,
        options: &SolveOptions,
        gain: f64,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let started = Instant::now();
        let initial = start.map(|s| DispatchInitial::new(self, s)).transpose()?;
        let mut points = self.operating_points.operating_boundaries(self);
        if let Some(start) = initial.as_ref() {
            let mut columns: Vec<_> = start
                .flow
                .iter()
                .flatten()
                .copied()
                .chain(start.tunnel_flow.iter().flatten().copied())
                .chain(
                    self.routing
                        .outlets
                        .iter()
                        .flat_map(|&e| start.river_withdrawal[e].iter().copied()),
                )
                .collect();
            self.routing.complete_columns(&mut columns);
            if let Some(refined) = points.with_level_crossings(self, &start.storage, &columns) {
                points = refined;
            }
        }
        let mut warm = None;
        let mut last = None;
        let mut best_feasible: Option<Schedule> = None;
        let mut started_verified = false;
        let mut started_lowest = false;
        let mut remaining = gain;
        loop {
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            if budget.time_limit <= 0. {
                return best_feasible.or(last).ok_or(Error::TimeLimit);
            }
            deadline.check()?;
            let (result, verified) = self.dispatch_on_points(
                controls.clone(),
                warm.as_ref().or(start),
                &points,
                &budget,
                remaining,
                deadline,
            )?;
            if let Some(feasible) = verified
                && best_feasible
                    .as_ref()
                    .is_none_or(|b| feasible.objective > b.objective)
            {
                best_feasible = Some(feasible);
            }
            if result.validation.feasible {
                return Ok(match best_feasible {
                    Some(b) if b.objective > result.objective => b,
                    _ => result,
                });
            }
            if options.time_limit - started.elapsed().as_secs_f64() <= 0.01 {
                return Ok(best_feasible.unwrap_or(result));
            }
            // No small change of this water plan reduces its excess, and more
            // observations only add limits. Approach the limits from the other
            // side once.
            if result.solver_status == Some(nlp::SolverStatus::LocalInfeasibility)
                && best_feasible.is_none()
                && !started_lowest
            {
                started_lowest = true;
                if let Some(lowest) = self.lowest_discharge(&result, &controls, deadline)? {
                    warm = Some(lowest);
                    remaining = gain;
                    last = Some(result);
                    continue;
                }
            }
            if let Some(refined) = points.with_violations(self, &result, deadline)? {
                // The new observations add limits to a plan that has its income.
                // Only return to them.
                points = refined;
                warm = Some(StartingPoint::from_schedule(self, &result)?);
                remaining = f64::INFINITY;
                started_verified = false;
            } else if let Some(verified) = best_feasible.as_ref().filter(|_| !started_verified) {
                // No crossing is missing: the solve failed to restore the
                // observed limits from a violating start. A verified schedule
                // obeys them at every crossing, so start from it instead.
                warm = Some(StartingPoint::from_schedule(self, verified)?);
                remaining = gain;
                started_verified = true;
            } else {
                return Ok(best_feasible.unwrap_or(result));
            }
            last = Some(result);
        }
    }

    /// The water plan of `schedule` with every running unit at its lowest
    /// discharge, where all upper limits on flow and power are slack.
    fn lowest_discharge(
        &self,
        schedule: &Schedule,
        plan: &DiscreteControls,
        deadline: Deadline,
    ) -> Result<Option<StartingPoint>, Error> {
        let mut controls = schedule.controls()?;
        for (g, row) in controls.unit_flow.iter_mut().enumerate() {
            for (t, q) in row.iter_mut().enumerate() {
                if plan.unit_on[g][t] {
                    *q = self.data.operating.units[g][t].flow.min;
                }
            }
        }
        match self.reconstruct_before(&controls, deadline) {
            Ok(physical) => StartingPoint::from_schedule(self, &physical).map(Some),
            Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => Ok(None),
            Err(error) => Err(error),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn dispatch_on_points(
        &self,
        controls: DiscreteControls,
        start: Option<&StartingPoint>,
        points: &OperatingPoints,
        options: &SolveOptions,
        gain: f64,
        deadline: Deadline,
    ) -> Result<(Schedule, Option<Schedule>), Error> {
        deadline.check()?;
        let Dispatch { problem, variables } =
            build_dispatch(self, &controls, start, points, deadline)?;
        let mut budget = options.clone();
        budget.time_limit = options.time_limit.min(deadline.remaining());
        if budget.time_limit <= 0. {
            return Err(Error::TimeLimit);
        }
        let mut replay = |x: &[f64]| {
            let schedule = variables.replay(self, &controls, x, deadline).ok()?;
            let states = variables.states(self, &schedule);
            let feasible = schedule.validation.feasible
                && (controls.river_on.is_empty()
                    || StartingPoint::from_schedule(self, &schedule)
                        .is_ok_and(|p| p.controls == controls));
            Some(nlp::Replayed { feasible, states })
        };
        let point = nlp::solve(problem, &budget, deadline, gain, Some(&mut replay))?;
        // The result of the solve is worth this replay even after the deadline.
        let schedule = |x: &[f64]| {
            variables.reconstruct(self, &controls, x, options.tolerance, Deadline::default())
        };
        let verified = point.verified.as_deref().map(schedule).transpose()?;
        let last = schedule(&point.x);
        let (mut schedule, fallback) = match (last, verified) {
            // A solution that violates a limit in physical replay shows that
            // the problem lacks an operating crossing, whatever its revenue.
            // Keep the verified schedule while adding it.
            (Ok(s), Some(best)) if !s.validation.feasible && point.status.converged() => {
                (s, Some(best))
            }
            (Ok(s), None) => (s, None),
            (_, Some(best)) => (best, None),
            (Err(error), None) => return Err(error),
        };
        schedule.solver_status = Some(point.status);
        schedule.iterations = point.iterations;
        Ok((schedule, fallback))
    }
}

/// Repeated solves for one set of fixed decisions:
///
/// ```text
///   restore   find a schedule that keeps the limits, on the present steps
///   check     replay it on finer steps
///   improve   accepted: raise its income and check again
///   refine    rejected: divide steps or move limits inward, then restore
/// ```
struct Improvement<'a, 'c> {
    case: &'a PreparedProblem<'c>,
    controls: DiscreteControls,
    options: &'a SolveOptions,
    purpose: Purpose,
    deadline: Deadline<'a>,
    started: Instant,
    /// The case on the present steps, unless they are its own.
    steps: Option<PreparedProblem<'c>>,
    /// Machine limits moved inward by the excess that finer steps showed, and
    /// the present steps with them. Solves use these limits; the check on
    /// finer steps uses the physical ones.
    limits: Option<OperatingData>,
    restricted: Option<PreparedProblem<'c>>,
    /// Largest limit excess on finer steps since the last accepted schedule.
    excess: f64,
    /// Share of income that the last solve may have left.
    accuracy: f64,
    best: Option<Schedule>,
}

/// What a replay on finer steps says about a schedule.
enum Check {
    Accepted,
    /// Another choice of steps will not help.
    Final,
    /// With the finer schedule and its step errors.
    Refine(Box<(Schedule, TimeRefinement)>),
    /// The hydraulic equations have no solution on the steps of one component,
    /// if known.
    Failed(Option<usize>),
}

impl Improvement<'_, '_> {
    fn physics(&self) -> &PreparedProblem<'_> {
        self.steps.as_ref().unwrap_or(self.case)
    }

    fn problem(&self) -> &PreparedProblem<'_> {
        self.restricted.as_ref().unwrap_or(self.physics())
    }

    fn remaining(&self) -> f64 {
        let own = self.options.time_limit - self.started.elapsed().as_secs_f64();
        own.min(self.deadline.remaining())
    }

    fn out_of_time(&self) -> bool {
        self.remaining() <= 0.01
    }

    fn run(
        &mut self,
        start: Option<&StartingPoint>,
        found: &mut dyn FnMut(&Schedule),
    ) -> Result<Schedule, Error> {
        let mut result = self
            .restore(start, self.accuracy)?
            .ok_or(Error::TimeLimit)?;
        let mut restored = true;
        loop {
            // Step differences estimate discretization error only after the
            // algebraic water and pressure equations have been solved. A
            // violated operating bound alone does not prevent that estimate.
            let tolerance = self.options.tolerance.max(PHYSICAL);
            if result.validation.water_balance > tolerance
                || result.validation.pressure_balance > HEAD * tolerance
            {
                return Ok(self.best.take().unwrap_or(result));
            }
            let next = if !result.validation.feasible && !restored && !self.out_of_time() {
                // Restore the improved water plan with its current crossing
                // observations before accepting or discarding its revenue.
                StartingPoint::from_schedule(self.problem(), &result)?
            } else {
                let check = self.check(&mut result)?;
                if matches!(check, Check::Accepted) {
                    let settled = self.accept(&result, restored);
                    found(&result);
                    if settled || self.out_of_time() {
                        return Ok(self.best.take().unwrap());
                    }
                    result = self.improve(&result)?;
                    restored = false;
                    self.deadline.check()?;
                    continue;
                }
                // A finite-grid solution is not an accepted time trajectory
                // until the independently finer physics and numerical
                // comparison pass.
                result.validation.feasible = false;
                let next = if self.deadline.check().is_err() || self.out_of_time() {
                    None
                } else {
                    self.refine(&result, check)?
                };
                let Some(next) = next else {
                    return Ok(self.best.take().unwrap_or(result));
                };
                next
            };
            self.deadline.check()?;
            // The steps or limits changed, not the plan. Only return to them,
            // so that the steps can settle.
            let Some(schedule) = self.restore(Some(&next), f64::INFINITY)? else {
                return Ok(self.best.take().unwrap_or(result));
            };
            (result, restored) = (schedule, true);
        }
    }

    /// A schedule with the fixed decisions near `start`: its reconstruction if
    /// that keeps the limits, else a solve that may leave the share `gain` of
    /// income. `None` without time for either.
    fn restore(&self, start: Option<&StartingPoint>, gain: f64) -> Result<Option<Schedule>, Error> {
        if self.out_of_time() {
            return Ok(None);
        }
        let problem = self.problem();
        let physical = match start {
            None => None,
            Some(point) => {
                let controls = point.physical_controls(problem)?;
                match problem.reconstruct_before(&controls, self.deadline) {
                    Ok(schedule) => Some(schedule),
                    Err(e) if e.failed_replay() || matches!(e, Error::Input(_)) => None,
                    Err(error) => return Err(error),
                }
            }
        };
        let projected = physical
            .as_ref()
            .map(|s| StartingPoint::from_schedule(problem, s))
            .transpose()?;
        let feasible = physical.as_ref().is_some_and(|s| s.validation.feasible)
            && projected
                .as_ref()
                .is_some_and(|p| p.controls == self.controls);
        if feasible || self.out_of_time() {
            return Ok(physical);
        }
        self.solve(projected.as_ref().or(start), self.remaining(), gain)
            .map(Some)
    }

    fn solve(
        &self,
        start: Option<&StartingPoint>,
        time_limit: f64,
        gain: f64,
    ) -> Result<Schedule, Error> {
        let budget = SolveOptions {
            time_limit,
            ..self.options.clone()
        };
        let controls = self.controls.clone();
        self.problem()
            .dispatch_on_grid(controls, start, &budget, gain, self.deadline)
    }

    /// Replay on finer steps, with the physical limits.
    fn check(&self, result: &mut Schedule) -> Result<Check, Error> {
        let accuracy = &self.options.time_accuracy;
        match self
            .physics()
            .replay_before(result, accuracy, self.deadline)
        {
            Ok((fine, error, refinement)) => {
                let converged = error.converged();
                if converged && fine.validation.feasible && !result.validation.feasible {
                    // Limits moved inward guide the solver. The physical ones
                    // decide.
                    self.release(result)?;
                }
                result.time_error = Some(error);
                let feasible = [result.validation.feasible, fine.validation.feasible];
                Ok(match (converged, feasible) {
                    (true, [true, true]) => Check::Accepted,
                    (true, [false, false]) => Check::Final,
                    _ => Check::Refine(Box::new((fine, refinement))),
                })
            }
            Err(Error::HydraulicStep { component, .. }) => Ok(Check::Failed(Some(component))),
            Err(error) if error.failed_attempt() => Ok(Check::Failed(None)),
            // This trajectory came from the optimizer. A point outside the
            // domain of replay leaves the verified plan available.
            Err(Error::Input(_)) => Err(Error::NoSolution(
                "nonlinear iterate cannot be replayed".into(),
            )),
            Err(error) => Err(error),
        }
    }

    /// Judge a schedule that misses limits moved inward by the physical ones.
    fn release(&self, result: &mut Schedule) -> Result<(), Error> {
        if self.restricted.is_none() {
            return Ok(());
        }
        let controls = result.controls()?;
        match self.physics().reconstruct_before(&controls, self.deadline) {
            Ok(physical) if physical.validation.feasible => {
                let (status, iterations) = (result.solver_status, result.iterations);
                *result = physical;
                (result.solver_status, result.iterations) = (status, iterations);
                Ok(())
            }
            Ok(_) => Ok(()),
            Err(error) if error.failed_attempt() || matches!(error, Error::Input(_)) => Ok(()),
            Err(error) => Err(error),
        }
    }

    /// Keep an accepted schedule if it is the best. Returns whether more
    /// accurate solves have nothing to add.
    fn accept(&mut self, result: &Schedule, restored: bool) -> bool {
        // Value a plan first as accurately as time steps must be, then to the
        // error that finer steps showed. Plans cannot be told apart below that
        // error.
        let income = result.objective.abs().max(1.);
        let accuracy = match (self.purpose, &result.time_error) {
            (Purpose::Optimum, _) => 0.,
            (Purpose::Value, Some(error)) => error.objective_difference / income,
            (Purpose::Value, _) => self.options.time_accuracy.relative_objective,
        };
        let gain = self
            .best
            .as_ref()
            .map_or(f64::INFINITY, |s| result.objective - s.objective);
        // A repair costs income, so its result is not as accurate as the solve
        // before it. Repeat both while that raises income.
        let settled = result.solver_status == Some(nlp::SolverStatus::Optimal)
            || if restored {
                gain <= accuracy.max(INCOME) * income
            } else {
                self.accuracy <= 2. * accuracy
            };
        self.accuracy = accuracy;
        self.excess = f64::INFINITY;
        if gain >= 0. {
            self.best = Some(result.clone());
        }
        settled
    }

    /// Raise the income of an accepted schedule. Near the time limit, keep
    /// time to check the result on finer steps and to repair the violations
    /// that these expose.
    fn improve(&self, result: &Schedule) -> Result<Schedule, Error> {
        let point = StartingPoint::from_schedule(self.problem(), result)?;
        self.solve(Some(&point), self.remaining() / 2., self.accuracy)
    }

    /// Change the steps or limits that a check rejected and return the point to
    /// go on from. `None` if there is nothing left to change.
    fn refine(&mut self, result: &Schedule, check: Check) -> Result<Option<StartingPoint>, Error> {
        let (fine, component) = match check {
            Check::Refine(fine) => (Some(*fine), None),
            Check::Failed(component) => (None, component),
            Check::Accepted | Check::Final => return Ok(None),
        };
        let mut grids = result.time.component_grids();
        let mut transport_substeps = result.transport_substeps;
        let excess = fine
            .as_ref()
            .map_or(f64::INFINITY, |(fine, _)| fine.validation.operating_limits);
        let resolved = fine.as_ref().is_some_and(|(_, r)| r.resolved());
        // Where the steps resolve the water plan and only its limits remain
        // exceeded, moving them inward suffices while that works.
        let limits_only = resolved && excess <= self.excess / 2.;
        self.excess = excess;
        if let Some(component) = component {
            if let Some(grid) = grids.get_mut(component) {
                *grid = bisect(grid);
            }
        } else if !limits_only {
            (grids, transport_substeps) = self.problem().next_time_partitions(
                result,
                fine.as_ref().map(|(fine, refinement)| (fine, refinement)),
                &self.options.time_accuracy,
                self.deadline,
            )?;
        }
        let same_steps = grids == result.time.component_grids()
            && transport_substeps == result.transport_substeps;
        if same_steps && !resolved {
            return Ok(None);
        }
        let initial = fine.as_ref().map_or(result, |(fine, _)| fine);
        let point = StartingPoint::from_schedule(self.problem(), initial)?;
        let steps = self
            .case
            .on_components_before(&grids, transport_substeps, self.deadline)?;
        if let Some(fine) = fine.as_ref().and_then(|(_, r)| r.ranges.as_ref()) {
            let coarse = OperatingPoints::operating_ranges(self.physics(), result, self.deadline)?;
            let physical = &self.case.data.operating;
            let previous = self.limits.as_ref().unwrap_or(physical);
            let restricted = previous.restricted(physical, &coarse, fine);
            // Neither the steps nor any limit explains the excess.
            if resolved && restricted.is_none() {
                return Ok(None);
            }
            self.limits = restricted.or(self.limits.take());
        }
        self.restricted = self
            .limits
            .clone()
            .map(|limits| steps.with_limits(limits, self.deadline))
            .transpose()?;
        self.steps = Some(steps);
        Ok(Some(point))
    }
}
