//! Continuous dispatch with fixed discrete decisions, hydraulic restoration and replay.
use crate::numerics::accuracy::{HEAD, INCOME, PHYSICAL};
use crate::{
    Error, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    numerics::time_grid::TimeDiscretization,
    operation::{data::OperatingData, points::OperatingPoints},
    optimization::{
        dispatch::{Dispatch, DispatchInitial, build_dispatch},
        nlp,
        start::{DiscreteControls, StartingPoint},
    },
};
use std::time::Instant;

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
        self.refine_until(controls, None, options, &mut |_| {})
    }

    /// Improve dispatch from physical controls. With a `plan`, its decisions
    /// stay fixed even if the controls need repair to reach them, and income is
    /// optimized only as far as the comparison with other plans needs.
    pub(super) fn refine_until(
        &self,
        controls: &crate::Controls,
        plan: Option<&DiscreteControls>,
        options: &SolveOptions,
        found: &mut dyn FnMut(&Schedule),
    ) -> Result<Schedule, Error> {
        options.validate()?;
        let started = Instant::now();
        let deadline = Deadline::after(started, options.time_limit);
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
                Deadline::after(started, options.time_limit * 0.5),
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
        let mut mesh = start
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
        // Machine limits moved inward by the excess that finer steps showed,
        // and the same steps with them. Solves use these limits; the check on
        // finer steps uses the physical ones.
        let mut limits: Option<OperatingData> = None;
        let mut restricted: Option<PreparedProblem<'_>> = None;
        // Largest limit excess on finer steps since the last verified plan.
        let mut excess = f64::INFINITY;
        // Share of income that the last income solve may have left.
        let mut remaining = f64::INFINITY;
        let mut warm = None;
        let mut current: Option<Schedule> = None;
        let mut best: Option<Schedule> = None;
        let mut last = None;
        // Time steps and limit excess when no local change could restore it.
        let mut unrestored: Option<(usize, f64)> = None;
        let outcome = (|| loop {
            deadline.check()?;
            let physics = mesh.as_ref().unwrap_or(self);
            let problem = restricted.as_ref().unwrap_or(physics);
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            let restoring = current.is_none();
            if restoring {
                if budget.time_limit <= 0.01 {
                    return best.take().or(last.take()).ok_or(Error::TimeLimit);
                }
                let initial = warm.as_ref().or(start);
                let physical = if let Some(point) = initial {
                    match problem.reconstruct_before(&point.physical_controls(problem)?, deadline) {
                        Ok(s) => Some(s),
                        Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => {
                            None
                        }
                        Err(error) => return Err(error),
                    }
                } else {
                    None
                };
                let projected = physical
                    .as_ref()
                    .map(|s| StartingPoint::from_schedule(problem, s))
                    .transpose()?;
                let feasible = physical.as_ref().is_some_and(|s| s.validation.feasible)
                    && projected.as_ref().is_some_and(|p| p.controls == controls);
                budget.time_limit = options.time_limit - started.elapsed().as_secs_f64();
                current = if feasible || budget.time_limit <= 0.01 {
                    physical
                } else {
                    Some(problem.dispatch_on_grid(
                        controls.clone(),
                        projected.as_ref().or(initial),
                        &budget,
                        // The plan decides the first water plan. Later ones
                        // only repair what finer steps showed.
                        if warm.is_none() {
                            nlp::Termination::Feasibility
                        } else {
                            nlp::Termination::Repair
                        },
                        deadline,
                    )?)
                };
            }
            let Some(mut result) = current.take() else {
                return best.take().or(last.take()).ok_or(Error::TimeLimit);
            };
            // Step differences estimate discretization error only after the
            // algebraic water and pressure equations have been solved. A
            // violated operating bound alone does not prevent that estimate.
            let tolerance = options.tolerance.max(PHYSICAL);
            if result.validation.water_balance > tolerance
                || result.validation.pressure_balance > HEAD * tolerance
            {
                return Ok(best.take().unwrap_or(result));
            }
            if restoring
                && !result.validation.feasible
                && result.solver_status == Some(nlp::SolverStatus::LocalInfeasibility)
            {
                // An excess caused by the time steps falls at least linearly
                // with them. Halving steps leaves `2 e' − e` of any other
                // excess, which no finer partition can remove.
                let excess = result.validation.operating_limits;
                let steps = problem.mesh.dt.len();
                match unrestored {
                    Some((before, _)) if steps < 2 * before => {}
                    Some((_, before)) if 2. * excess - before > tolerance => {
                        return Ok(best.take().unwrap_or(result));
                    }
                    _ => unrestored = Some((steps, excess)),
                }
            }
            if !result.validation.feasible
                && !restoring
                && options.time_limit - started.elapsed().as_secs_f64() > 0.01
            {
                // Restore the improved water plan with its current crossing
                // observations before accepting or discarding its revenue.
                warm = Some(StartingPoint::from_schedule(problem, &result)?);
                last = Some(result);
                continue;
            }
            let mut rejected_component: Option<usize> = None;
            let replayed = physics.replay_before(&result, &options.time_accuracy, deadline);
            let replay = match replayed {
                Ok((fine, error, refinement)) => {
                    let converged =
                        result.validation.feasible && fine.validation.feasible && error.converged();
                    if !result.validation.feasible && !fine.validation.feasible && error.converged()
                    {
                        return Ok(best.take().unwrap_or(result));
                    }
                    result.time_error = Some(error);
                    Some((fine, converged, refinement))
                }
                Err(Error::HydraulicStep { component, .. }) => {
                    rejected_component = Some(component);
                    None
                }
                Err(error) if error.failed_attempt() => None,
                Err(Error::Input(_)) => {
                    // This trajectory came from the optimizer. A point outside
                    // the domain of replay leaves the verified plan available.
                    return Err(Error::NoSolution(
                        "nonlinear iterate cannot be replayed".into(),
                    ));
                }
                Err(error) => return Err(error),
            };
            let converged = replay.as_ref().is_some_and(|(_, converged, _)| *converged);

            if converged {
                // Value a plan first as accurately as time steps must be, then
                // to the error that finer steps showed. Plans cannot be told
                // apart below that error.
                let income = result.objective.abs().max(1.);
                let accuracy = match (purpose, &result.time_error) {
                    (Purpose::Optimum, _) => 0.,
                    (Purpose::Value, Some(error)) if remaining.is_finite() => {
                        error.objective_difference / income
                    }
                    (Purpose::Value, _) => options.time_accuracy.relative_objective,
                };
                let gain = best
                    .as_ref()
                    .map_or(f64::INFINITY, |s| result.objective - s.objective);
                // A repair costs income, so its result is not as accurate as the
                // solve before it. Repeat both while that raises income.
                let settled = result.solver_status == Some(nlp::SolverStatus::Optimal)
                    || if restoring {
                        gain <= accuracy.max(INCOME) * income
                    } else {
                        remaining <= 2. * accuracy
                    };
                remaining = accuracy;
                if gain >= 0. {
                    best = Some(result.clone());
                }
                excess = f64::INFINITY;
                budget.time_limit = options.time_limit - started.elapsed().as_secs_f64();
                found(&result);
                if budget.time_limit <= 0.01 || settled {
                    return Ok(best.take().unwrap());
                }
                let point = StartingPoint::from_schedule(problem, &result)?;
                // Near the time limit, keep time to check the result on finer
                // steps and to repair the violations that these expose.
                budget.time_limit /= 2.;
                current = match problem.dispatch_on_grid(
                    controls.clone(),
                    Some(&point),
                    &budget,
                    nlp::Termination::Optimality { gain: remaining },
                    deadline,
                ) {
                    Ok(s) => Some(s),
                    Err(error) if error.failed_replay() => {
                        return Ok(best.take().unwrap());
                    }
                    Err(error) => return Err(error),
                };
                continue;
            }
            // A finite-grid solution is not an accepted time trajectory until
            // the independently finer physics and numerical comparison pass.
            result.validation.feasible = false;
            if deadline.check().is_err()
                || options.time_limit - started.elapsed().as_secs_f64() <= 0.01
            {
                return Ok(best.take().unwrap_or(result));
            }
            let previous = excess;
            excess = replay
                .as_ref()
                .map_or(f64::INFINITY, |(fine, ..)| fine.validation.operating_limits);
            let resolved = replay
                .as_ref()
                .is_some_and(|(_, _, refinement)| refinement.resolved());
            let (grids, transport_substeps) = if resolved && excess <= previous / 2. {
                // The steps resolve the water plan and only its limits remain
                // exceeded. Moving them inward suffices while that works.
                (result.time.component_grids(), result.transport_substeps)
            } else if let Some(component) = rejected_component {
                let mut grids = result.time.component_grids();
                if let Some(grid) = grids.get_mut(component) {
                    *grid = crate::numerics::time_grid::bisect(grid);
                }
                (grids, result.transport_substeps)
            } else {
                problem.next_time_partitions(
                    &result,
                    replay
                        .as_ref()
                        .map(|(fine, _, refinement)| (fine, refinement)),
                    &options.time_accuracy,
                    deadline,
                )?
            };
            let same_steps = grids == result.time.component_grids()
                && transport_substeps == result.transport_substeps;
            if same_steps && !resolved {
                return Ok(best.take().unwrap_or(result));
            }
            let initial = replay.as_ref().map_or(&result, |(fine, _, _)| fine);
            warm = Some(StartingPoint::from_schedule(problem, initial)?);
            let steps = self.on_components_before(&grids, transport_substeps, deadline)?;
            if let Some(fine) = replay.as_ref().and_then(|(_, _, r)| r.ranges.as_ref()) {
                let coarse = OperatingPoints::operating_ranges(physics, &result, deadline)?;
                let physical = &self.data.operating;
                let previous = limits.as_ref().unwrap_or(physical);
                limits = Some(previous.restricted(physical, &coarse, fine));
            }
            restricted = limits
                .clone()
                .map(|limits| steps.with_limits(limits, deadline))
                .transpose()?;
            mesh = Some(steps);
            last = Some(result);
        })();
        match outcome {
            Err(error) if error.failed_replay() && best.is_some() => Ok(best.unwrap()),
            outcome => outcome,
        }
    }

    pub(super) fn dispatch_on_grid(
        &self,
        controls: DiscreteControls,
        start: Option<&StartingPoint>,
        options: &SolveOptions,
        termination: nlp::Termination,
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
        let mut best_trial: Option<Schedule> = None;
        let mut started_verified = false;
        let mut started_lowest = false;
        loop {
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            if budget.time_limit <= 0. {
                return best_feasible
                    .or(best_trial)
                    .or(last)
                    .ok_or(Error::TimeLimit);
            }
            deadline.check()?;
            let (result, verified) = self.dispatch_on_points(
                controls.clone(),
                warm.as_ref().or(start),
                &points,
                &budget,
                termination,
                deadline,
            )?;
            if let Some(feasible) = verified
                && best_feasible
                    .as_ref()
                    .is_none_or(|b| feasible.objective > b.objective)
            {
                best_feasible = Some(feasible);
            }
            let tolerance = options.tolerance.max(PHYSICAL);
            if matches!(termination, nlp::Termination::Optimality { .. })
                && result.validation.water_balance <= tolerance
                && result.validation.pressure_balance <= HEAD * tolerance
                && result.objective.is_finite()
                && best_trial
                    .as_ref()
                    .is_none_or(|s| result.objective > s.objective)
            {
                // Keep a useful water plan for restoration if a later solve
                // with added crossing observations is interrupted. Its physical
                // validation remains unchanged; this does not accept the trial.
                best_trial = Some(result.clone());
            }
            if result.validation.feasible {
                return Ok(match best_feasible {
                    Some(b) if b.objective > result.objective => b,
                    _ => result,
                });
            }
            if options.time_limit - started.elapsed().as_secs_f64() <= 0.01 {
                return Ok(best_feasible.or(best_trial).unwrap_or(result));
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
                    last = Some(result);
                    continue;
                }
            }
            if let Some(refined) = points.with_violations(self, &result, deadline)? {
                points = refined;
                warm = Some(StartingPoint::from_schedule(self, &result)?);
                started_verified = false;
            } else if let Some(verified) = best_feasible.as_ref().filter(|_| !started_verified) {
                // No crossing is missing: the solve failed to restore the
                // observed limits from a violating start. A verified schedule
                // obeys them at every crossing, so start from it instead.
                warm = Some(StartingPoint::from_schedule(self, verified)?);
                started_verified = true;
            } else {
                return Ok(best_feasible.or(best_trial).unwrap_or(result));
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
        termination: nlp::Termination,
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
            let schedule = variables
                .replay(self, &controls, x, options.tolerance, deadline)
                .ok()?;
            let states = variables.states(self, &schedule);
            let feasible = schedule.validation.feasible
                && (controls.river_on.is_empty()
                    || StartingPoint::from_schedule(self, &schedule)
                        .is_ok_and(|p| p.controls == controls));
            Some(nlp::Replayed { feasible, states })
        };
        let point = nlp::solve(problem, &budget, termination, Some(&mut replay))?;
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
