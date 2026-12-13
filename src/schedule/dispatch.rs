//! Continuous dispatch with fixed discrete decisions, hydraulic restoration and replay.
use crate::{
    Error, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    numerics::time_grid::TimeDiscretization,
    operation::points::OperatingPoints,
    optimization::{
        commitment::{DiscreteControls, Proposal},
        dispatch::{Dispatch, DispatchInitial, DispatchObjective, build_dispatch},
        nlp,
    },
};
use std::time::Instant;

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
        options.validate()?;
        let started = Instant::now();
        let deadline = Deadline::after(started, options.time_limit);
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
            Err(error) => return Err(error),
        };
        // If replay exposes a limit violation, let dispatch change the flows.
        // Repeatedly subdividing a fixed water plan cannot repair an excursion.
        let mut physical = self.integrate_controls(
            physical,
            controls,
            &options.time_accuracy,
            Deadline::after(started, options.time_limit * 0.5),
            super::refinement::ReplayMode::UntilViolation,
        )?;
        let start = Proposal::from_schedule(self, &physical)?;
        let mut budget = options.clone();
        budget.time_limit -= started.elapsed().as_secs_f64();
        if budget.time_limit <= 0.01 {
            physical.validation.feasible &=
                physical.time_error.as_ref().is_some_and(|e| e.converged());
            return Ok(physical);
        }
        let refined = self.dispatch(start.controls.clone(), Some(&start), &budget, deadline);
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
            Err(Error::Solver(_) | Error::HydraulicStep { .. }) if accepted => Ok(physical),
            result => result,
        }
    }

    /// Minimize the time-integrated squared displacement of water flows
    /// subject to this grid's equations and the given discrete controls.
    pub(crate) fn project_flows(
        &self,
        controls: &crate::Controls,
        options: &SolveOptions,
    ) -> Result<Schedule, Error> {
        let deadline = Deadline::after(Instant::now(), options.time_limit);
        let target = self.reconstruct_before(controls, deadline)?;
        let point = Proposal::from_schedule(self, &target)?;
        self.dispatch_with_objective(
            point.controls.clone(),
            Some(&point),
            options,
            DispatchObjective::FlowDistance,
            deadline,
        )
    }

    pub(super) fn dispatch(
        &self,
        controls: DiscreteControls,
        start: Option<&Proposal>,
        options: &SolveOptions,
        deadline: Deadline,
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
        let mut warm = None;
        let mut current: Option<Schedule> = None;
        let mut best: Option<Schedule> = None;
        let mut last = None;
        let mut revenue_optimized = false;
        let outcome = (|| loop {
            deadline.check()?;
            let problem = mesh.as_ref().unwrap_or(self);
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            let restoring = current.is_none();
            if restoring {
                if budget.time_limit <= 0.01 {
                    return best.take().or(last.take()).ok_or_else(|| Error::Solver("dispatch time allowance expired before a physical trajectory was available".into()));
                }
                let initial = warm.as_ref().or(start);
                let physical = if let Some(point) = initial {
                    match problem.reconstruct_before(&point.physical_controls(problem)?, deadline) {
                        Ok(s) => Some(s),
                        Err(Error::Input(_) | Error::Solver(_) | Error::HydraulicStep { .. }) => {
                            None
                        }
                        Err(error) => return Err(error),
                    }
                } else {
                    None
                };
                let projected = physical
                    .as_ref()
                    .map(|s| Proposal::from_schedule(problem, s))
                    .transpose()?;
                let feasible = physical.as_ref().is_some_and(|s| s.validation.feasible)
                    && projected.as_ref().is_some_and(|p| p.controls == controls);
                if !feasible {
                    // Refinement can expose a violated bound. A subsequent
                    // repair changes controls, so the prior revenue solve no
                    // longer suffices for the repaired trajectory.
                    revenue_optimized = false;
                }
                budget.time_limit = options.time_limit - started.elapsed().as_secs_f64();
                let revenue = if !feasible && projected.is_some() && budget.time_limit > 0.02 {
                    // The water and pressure equations already have a reconstructed
                    // start. Let revenue guide the first correction of operating
                    // limits, retaining time for recovery and finer replay.
                    let mut trial = budget.clone();
                    trial.time_limit /= 2.;
                    match problem.dispatch_with_objective(
                        controls.clone(),
                        projected.as_ref(),
                        &trial,
                        DispatchObjective::Revenue,
                        deadline,
                    ) {
                        Ok(result) if result.validation.feasible => Some(result),
                        Ok(_) | Err(Error::Solver(_) | Error::HydraulicStep { .. }) => None,
                        Err(error) => return Err(error),
                    }
                } else {
                    None
                };
                budget.time_limit = options.time_limit - started.elapsed().as_secs_f64();
                current = if revenue.is_some() {
                    revenue_optimized = true;
                    revenue
                } else if feasible {
                    physical
                } else if budget.time_limit > 0.01 {
                    // Restore the water plan before optimizing revenue or
                    // interpreting integration differences as mesh error.
                    let restored = match problem.dispatch_with_objective(
                        controls.clone(),
                        projected.as_ref().or(initial),
                        &budget,
                        DispatchObjective::FlowDistance,
                        deadline,
                    ) {
                        Ok(restored) => restored,
                        Err(Error::Solver(_) | Error::HydraulicStep { .. }) if best.is_some() => {
                            return Ok(best.take().unwrap());
                        }
                        Err(error) => return Err(error),
                    };
                    let remaining = options.time_limit - started.elapsed().as_secs_f64();
                    let restored = match physical.as_ref() {
                        Some(target)
                            if restored.validation.feasible
                                && restored.objective < target.objective
                                && remaining > 0.01 =>
                        {
                            problem.restore_on_segment(
                                restored, target, &controls, remaining, deadline,
                            )?
                        }
                        _ => restored,
                    };
                    Some(restored)
                } else {
                    physical
                };
            }
            let Some(mut result) = current.take() else {
                return best.take().or(last.take()).ok_or_else(|| {
                    Error::Solver("dispatch time allowance expired during reconstruction".into())
                });
            };
            // Step differences estimate discretization error only after the
            // algebraic water and pressure equations have been solved. A
            // violated operating bound alone does not prevent that estimate.
            let tolerance = options.tolerance.max(1e-7);
            if result.validation.water_balance > tolerance
                || result.validation.pressure_balance > 100. * tolerance
            {
                return Ok(best.take().unwrap_or(result));
            }
            if !result.validation.feasible
                && !restoring
                && options.time_limit - started.elapsed().as_secs_f64() > 0.01
            {
                // Restore the improved water plan with its current crossing
                // observations before accepting or discarding its revenue.
                warm = Some(Proposal::from_schedule(problem, &result)?);
                last = Some(result);
                continue;
            }
            let mut rejected_component: Option<usize> = None;
            let replay = match problem.replay_before(&result, &options.time_accuracy, deadline) {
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
                Err(Error::Solver(_)) => None,
                Err(Error::Input(_)) => {
                    // This trajectory came from the optimizer. A point outside
                    // the domain of replay leaves the verified plan available.
                    return Err(Error::Solver("nonlinear iterate cannot be replayed".into()));
                }
                Err(error) => return Err(error),
            };
            let converged = replay.as_ref().is_some_and(|(_, converged, _)| *converged);

            if converged {
                if best
                    .as_ref()
                    .is_none_or(|s| result.objective >= s.objective)
                {
                    best = Some(result.clone());
                }
                budget.time_limit = options.time_limit - started.elapsed().as_secs_f64();
                if budget.time_limit <= 0.01 || revenue_optimized {
                    return Ok(best.take().unwrap());
                }
                let point = Proposal::from_schedule(problem, &result)?;
                // Revenue solves yield checkpoints while time remains to
                // reconstruct their controls and restore finer-grid feasibility.
                budget.time_limit /= 2.;
                current = match problem.dispatch_with_objective(
                    controls.clone(),
                    Some(&point),
                    &budget,
                    DispatchObjective::Revenue,
                    deadline,
                ) {
                    Ok(s) => Some(s),
                    Err(Error::Solver(_) | Error::HydraulicStep { .. }) => {
                        return Ok(best.take().unwrap());
                    }
                    Err(error) => return Err(error),
                };
                revenue_optimized = true;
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
            let (grids, transport_substeps) = if let Some(component) = rejected_component {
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
            if grids == result.time.component_grids()
                && transport_substeps == result.transport_substeps
            {
                return Ok(best.take().unwrap_or(result));
            }
            let initial = replay.as_ref().map_or(&result, |(fine, _, _)| fine);
            warm = Some(Proposal::from_schedule(problem, initial)?);
            mesh = Some(self.on_components_before(&grids, transport_substeps, deadline)?);
            last = Some(result);
        })();
        match outcome {
            Err(Error::Solver(_) | Error::HydraulicStep { .. }) if best.is_some() => {
                Ok(best.unwrap())
            }
            outcome => outcome,
        }
    }

    /// Continue a feasible water plan toward the starting controls. Phase I
    /// stops at its first feasible point, so its barriers can move controls
    /// much farther than necessary. This search keeps the better feasible
    /// endpoint and checks the original hydraulic equations at every trial.
    fn restore_on_segment(
        &self,
        mut best: Schedule,
        target: &Schedule,
        choices: &DiscreteControls,
        seconds: f64,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let started = Instant::now();
        let from = best.controls()?;
        let to = target.controls()?;
        if from.commitment != to.commitment || from.tunnel_opening != to.tunnel_opening {
            return Ok(best);
        }
        let mut controls = to.clone();
        let mut bracket = (0., 1.);
        while bracket.1 - bracket.0 > 1e-3
            && started.elapsed().as_secs_f64() < seconds
            && deadline.check().is_ok()
        {
            let step = (bracket.0 + bracket.1) * 0.5;
            for (trial, base, target) in [
                (&mut controls.unit_flow, &from.unit_flow, &to.unit_flow),
                (
                    &mut controls.river_opening,
                    &from.river_opening,
                    &to.river_opening,
                ),
            ] {
                for ((row, a), b) in trial.iter_mut().zip(base).zip(target) {
                    for ((v, &a), &b) in row.iter_mut().zip(a).zip(b) {
                        *v = (1. - step) * a + step * b;
                    }
                }
            }
            match self.reconstruct_before(&controls, deadline) {
                Ok(s)
                    if s.validation.feasible
                        && Proposal::from_schedule(self, &s)?.controls == *choices =>
                {
                    bracket.0 = step;
                    if s.objective > best.objective {
                        best = s;
                    }
                }
                Ok(_) | Err(Error::Solver(_) | Error::HydraulicStep { .. }) => bracket.1 = step,
                Err(error) => return Err(error),
            }
        }
        Ok(best)
    }

    pub(super) fn dispatch_with_objective(
        &self,
        controls: DiscreteControls,
        start: Option<&Proposal>,
        options: &SolveOptions,
        objective: DispatchObjective,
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
        loop {
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            if budget.time_limit <= 0. {
                return best_feasible.or(best_trial).or(last).ok_or_else(|| Error::Solver(
                    "nonlinear dispatch exceeded its time allowance before producing a trial point".into()));
            }
            deadline.check()?;
            let (result, verified) = self.dispatch_on_points(
                controls.clone(),
                warm.as_ref().or(start),
                &points,
                &budget,
                objective,
                deadline,
            )?;
            if let Some(feasible) = verified
                && best_feasible
                    .as_ref()
                    .is_none_or(|b| feasible.objective > b.objective)
            {
                best_feasible = Some(feasible);
            }
            let tolerance = options.tolerance.max(1e-7);
            if objective == DispatchObjective::Revenue
                && result.validation.water_balance <= tolerance
                && result.validation.pressure_balance <= 100. * tolerance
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
            let Some(refined) = points.with_violations(self, &result)? else {
                return Ok(best_feasible.or(best_trial).unwrap_or(result));
            };
            points = refined;
            warm = Some(Proposal::from_schedule(self, &result)?);
            last = Some(result);
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn dispatch_on_points(
        &self,
        controls: DiscreteControls,
        start: Option<&Proposal>,
        points: &OperatingPoints,
        options: &SolveOptions,
        objective: DispatchObjective,
        deadline: Deadline,
    ) -> Result<(Schedule, Option<Schedule>), Error> {
        deadline.check()?;
        let Dispatch { problem, variables } =
            build_dispatch(self, &controls, start, points, objective, deadline)?;
        let mut budget = options.clone();
        budget.time_limit = options.time_limit.min(deadline.remaining());
        if budget.time_limit <= 0. {
            return Err(Error::Solver("solve time allowance expired".into()));
        }
        let termination = match objective {
            DispatchObjective::Revenue => nlp::Termination::Optimality,
            DispatchObjective::FlowDistance => nlp::Termination::Feasibility,
        };
        let mut verified: Option<Schedule> = None;
        let mut check = |x: &[f64]| {
            if let Ok(schedule) =
                variables.reconstruct(self, &controls, x, options.tolerance, deadline)
                && schedule.validation.feasible
                && (controls.river_on.is_empty()
                    || Proposal::from_schedule(self, &schedule)
                        .is_ok_and(|p| p.controls == controls))
            {
                if verified
                    .as_ref()
                    .is_none_or(|s| s.objective < schedule.objective)
                {
                    verified = Some(schedule);
                }
                true
            } else {
                false
            }
        };
        let point = nlp::solve(problem, &budget, termination, Some(&mut check))?;
        let converged = point.status == 0 || point.status == 1;
        let (mut schedule, fallback) = match (verified, termination) {
            (Some(s), nlp::Termination::Feasibility) => (s, None),
            (best, _) => {
                match variables.reconstruct(self, &controls, &point.x, options.tolerance, deadline)
                {
                    Ok(s)
                        if s.validation.feasible
                            && best.as_ref().is_none_or(|b| s.objective >= b.objective) =>
                    {
                        (s, None)
                    }
                    // When the NLP converged to a higher-revenue point whose
                    // violation lies outside the current operating-point set,
                    // expose it so the outer loop can add the missing crossing
                    // while retaining the verified iterate as a fallback.
                    Ok(s)
                        if converged
                            && termination == nlp::Termination::Optimality
                            && best.as_ref().is_some_and(|b| s.objective > b.objective) =>
                    {
                        (s, best)
                    }
                    Ok(s) => (best.unwrap_or(s), None),
                    Err(error) => (best.ok_or(error)?, None),
                }
            }
        };
        schedule.solver_status = Some(point.status);
        schedule.iterations = point.iterations;
        Ok((schedule, fallback))
    }
}
