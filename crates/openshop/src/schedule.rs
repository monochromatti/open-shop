//! Nonlinear dispatch and independent evaluation of its physical equations.

use crate::deadline::Deadline;
use crate::dispatch::{DispatchObjective, build_dispatch};
use crate::trajectory::{Schedule, Validation};
use crate::{
    Error, ScheduleCase, SolveOptions,
    model::Topology,
    nlp::{self, Backend},
    river::Routing,
};
use std::{borrow::Cow, collections::VecDeque, sync::Arc, time::Instant};

/// Optimize unit states and tunnel gates with SCIP proposals and nonlinear dispatch.
/// Prescribed commitments remain fixed; other units can change commitment
/// between nonlinear solves. This search does not establish a global bound.
/// An infeasible or unfinished solve is reported through `validation.feasible`;
/// a solver's success flag alone does not establish physical feasibility.
pub struct SchedulingProblem<'a> {
    case: Cow<'a, ScheduleCase>,
    pub(crate) plan: Option<crate::planning_state::Plan>,
    pub(crate) schedule: Option<Schedule>,
    pub(crate) mesh: crate::time_discretization::TimeDiscretization,
    pub(crate) layout: crate::time_discretization::HydraulicLayout,
    pub(crate) topology: Arc<Topology>,
    pub(crate) routing: Routing,
    pub(crate) operating: Arc<crate::operating_data::OperatingData>,
    pub(crate) observations: crate::flow_requirements::FlowEquations,
    pub(crate) level_windows: crate::level_windows::LevelEquations,
    pub(crate) interlocks: Arc<crate::gate_interlocks::GateInterlocks>,
    pub(crate) operating_points: crate::operating_points::OperatingPoints,
    pub(crate) soft_limits: Arc<crate::soft_constraints::SoftLimits>,
    pub(crate) reserves: Arc<crate::reserves::ReserveData>,
    pub(crate) water_value: crate::river::LinearForm,
}

impl<'a> SchedulingProblem<'a> {
    pub(crate) fn from_owned(case: ScheduleCase) -> Result<Self, Error> {
        Self::prepare(Cow::Owned(case))
    }

    /// Validate inputs and prepare network incidence and transport once.
    pub fn new(case: &'a ScheduleCase) -> Result<Self, Error> {
        Self::prepare(Cow::Borrowed(case))
    }

    fn prepare(data: Cow<'a, ScheduleCase>) -> Result<Self, Error> {
        let case = data.as_ref();
        let topology = Arc::new(case.topology()?);
        let mesh = crate::time_discretization::TimeDiscretization::new(&case.grid, &case.grid)?;
        let soft_limits = Arc::new(crate::soft_constraints::SoftLimits::new(case, &topology)?);
        let operating = Arc::new(crate::operating_data::OperatingData::new(case, &topology)?);
        let reserves = Arc::new(crate::reserves::ReserveData::new(case, &topology)?);
        let layout = crate::time_discretization::HydraulicLayout::common(case, &topology, &mesh)?;
        let routing = Routing::on_layout(
            case,
            &topology,
            &operating,
            &layout,
            case.transport_substeps,
            Deadline::default(),
        )?;
        let observations =
            crate::flow_requirements::FlowEquations::new(case, &routing, &operating, &layout)?;
        let level_windows = crate::level_windows::LevelEquations::new(case, &routing, &layout)?;
        let interlocks = Arc::new(crate::gate_interlocks::GateInterlocks::new(
            case, &topology,
        )?);
        let operating_points = crate::operating_points::OperatingPoints::new(
            case, &routing, &mesh, &layout, &topology,
        );
        let water_value =
            crate::trajectory::water_value_change(case, &topology, &routing, &operating, &layout);
        Ok(Self {
            plan: None,
            schedule: None,
            mesh,
            layout,
            soft_limits,
            water_value,
            reserves,
            operating_points,
            interlocks,
            level_windows,
            observations,
            case: data,
            topology,
            routing,
            operating,
        })
    }
    pub(crate) fn on_mesh(
        &self,
        grid: &[f64],
        transport_substeps: usize,
    ) -> Result<SchedulingProblem<'_>, Error> {
        self.on_mesh_before(grid, transport_substeps, Deadline::default())
    }

    pub(crate) fn on_mesh_before(
        &self,
        grid: &[f64],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<SchedulingProblem<'_>, Error> {
        deadline.check()?;
        let case = self.case();
        let mesh = crate::time_discretization::TimeDiscretization::new(&case.grid, grid)?;
        let layout =
            crate::time_discretization::HydraulicLayout::common(case, &self.topology, &mesh)?;
        self.on_layout_before(mesh, layout, transport_substeps, deadline)
    }

    pub(crate) fn on_components_before(
        &self,
        grids: &[Vec<f64>],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<SchedulingProblem<'_>, Error> {
        use crate::time_discretization::{HydraulicLayout, TimeDiscretization};
        deadline.check()?;
        let layout = HydraulicLayout::local(self.case(), &self.topology, grids)?;
        let mut observation = self.case().grid.clone();
        for grid in grids {
            observation.extend_from_slice(grid);
        }
        observation.sort_unstable_by(f64::total_cmp);
        observation.dedup();
        let mesh = TimeDiscretization::new(&self.case().grid, &observation)?;
        self.on_layout_before(mesh, layout, transport_substeps, deadline)
    }

    pub(crate) fn on_time_before(
        &self,
        time: &crate::ScheduleTime,
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<SchedulingProblem<'_>, Error> {
        use crate::time_discretization::{HydraulicLayout, TimeDiscretization};
        deadline.check()?;
        let layout = HydraulicLayout::from_time(self.case(), &self.topology, time)?;
        let mesh = TimeDiscretization::new(&self.case().grid, &time.observation_grid())?;
        self.on_layout_before(mesh, layout, transport_substeps, deadline)
    }
    fn on_layout_before(
        &self,
        mesh: crate::time_discretization::TimeDiscretization,
        layout: crate::time_discretization::HydraulicLayout,
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<SchedulingProblem<'_>, Error> {
        let case = self.case();
        let routing = Routing::on_layout(
            case,
            &self.topology,
            &self.operating,
            &layout,
            transport_substeps,
            deadline,
        )?;
        deadline.check()?;
        let observations =
            crate::flow_requirements::FlowEquations::new(case, &routing, &self.operating, &layout)?;
        let level_windows = crate::level_windows::LevelEquations::new(case, &routing, &layout)?;
        let operating_points = crate::operating_points::OperatingPoints::new(
            case,
            &routing,
            &mesh,
            &layout,
            &self.topology,
        );
        let water_value = crate::trajectory::water_value_change(
            case,
            &self.topology,
            &routing,
            &self.operating,
            &layout,
        );
        Ok(SchedulingProblem {
            case: Cow::Borrowed(case),
            plan: None,
            schedule: None,
            mesh,
            layout,
            routing,
            observations,
            level_windows,
            operating_points,
            water_value,
            reserves: Arc::clone(&self.reserves),
            topology: Arc::clone(&self.topology),
            operating: Arc::clone(&self.operating),
            interlocks: Arc::clone(&self.interlocks),
            soft_limits: Arc::clone(&self.soft_limits),
        })
    }
    pub fn case(&self) -> &ScheduleCase {
        self.case.as_ref()
    }
    /// Optimize the current inputs, using any compatible controls retained
    /// from the last verified solve.
    pub fn solve(&mut self, options: &SolveOptions) -> Result<Schedule, Error> {
        let controls = self.plan.as_ref().map(|p| &p.controls);
        let mesh = self.plan.as_ref().map(|p| (&p.time, p.transport_substeps));
        let result = self.solve_with_backend(options, Backend::Ipopt, controls, mesh)?;
        self.remember(&result, &options.time_accuracy)?;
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
        let result = self.solve_with_backend(options, Backend::Ipopt, Some(controls), None)?;
        self.remember(&result, &options.time_accuracy)?;
        Ok(result)
    }
    /// Improve continuous dispatch from physical controls while holding unit
    /// commitments, river flow states and selectable tunnel positions fixed. A feasible supplied
    /// schedule is retained if refinement fails or reduces its revenue.
    /// This local refinement does not establish global optimality.
    pub fn refine(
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
                    self.layout.schedule_time(&self.topology).component_grids(),
                    self.routing.transport_substeps,
                    deadline,
                )?
                .1
            }
            Err(error) => return Err(error),
        };
        let mut physical = self.resolve_controls(
            physical,
            controls,
            &options.time_accuracy,
            Deadline::after(started, options.time_limit * 0.5),
        )?;
        let start = crate::commitment::Proposal::from_schedule(self, &physical)?;
        let mut budget = options.clone();
        budget.time_limit -= started.elapsed().as_secs_f64();
        if budget.time_limit <= 0.01 {
            physical.validation.feasible &=
                physical.time_error.as_ref().is_some_and(|e| e.converged());
            return Ok(physical);
        }
        let refined = self.dispatch(
            start.controls.clone(),
            Some(&start),
            &budget,
            Backend::Ipopt,
            deadline,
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
            Err(Error::Solver(_) | Error::HydraulicStep { .. }) if accepted => Ok(physical),
            result => result,
        }
    }

    fn solve_with_backend(
        &self,
        options: &SolveOptions,
        backend: Backend,
        initial: Option<&crate::Controls>,
        initial_mesh: Option<(&crate::ScheduleTime, usize)>,
    ) -> Result<Schedule, Error> {
        options.validate()?;
        let started = Instant::now();
        let deadline = Deadline::after(started, options.time_limit);
        let mut reference = match (initial, initial_mesh) {
            (Some(controls), Some((grid, transport_substeps))) => {
                match self
                    .on_time_before(grid, transport_substeps, deadline)
                    .and_then(|problem| problem.reconstruct_before(controls, deadline))
                {
                    Ok(schedule) => Some(schedule),
                    // Forecast and operating changes can invalidate a warm start.
                    Err(Error::Input(_) | Error::Solver(_) | Error::HydraulicStep { .. }) => None,
                    Err(error) => return Err(error),
                }
            }
            (Some(controls), None) => Some(match self.reconstruct_before(controls, deadline) {
                Ok(s) => s,
                Err(Error::HydraulicStep { .. }) => {
                    self.reconstruct_refining(
                        controls,
                        self.layout.schedule_time(&self.topology).component_grids(),
                        self.routing.transport_substeps,
                        deadline,
                    )?
                    .1
                }
                Err(error) => return Err(error),
            }),
            (None, _) => None,
        };
        if let (Some(schedule), Some(controls)) = (reference.take(), initial) {
            // Integrate the supplied physical plan before changing its controls.
            // Use part of the allowance for time accuracy, leaving time for
            // commitment and continuous dispatch when the plan is not feasible.
            let integration_deadline = Deadline::after(started, options.time_limit * 0.5);
            reference = Some(self.resolve_controls(
                schedule,
                controls,
                &options.time_accuracy,
                integration_deadline,
            )?);
        }
        let mut best = if reference.as_ref().is_some_and(|s| s.validation.feasible) {
            reference.take()
        } else {
            None
        };
        let mut excluded = Vec::new();
        let mut proposals = VecDeque::new();
        let mut dispatched = Vec::new();
        let mut last = None;
        let mut dispatch_error = None;
        let mut improved_commitment = false;
        while options.time_limit - started.elapsed().as_secs_f64() > 0.01 {
            let remaining = options.time_limit - started.elapsed().as_secs_f64();
            if proposals.is_empty() {
                // Before the first feasible dispatch, try assignments already
                // found by SCIP before spending time on another MILP.
                let maximum = if best.is_none() { 4 } else { 1 };
                proposals = match crate::commitment::propose(
                    self,
                    best.as_ref().or(reference.as_ref()),
                    &excluded,
                    remaining.min(options.time_limit / 4.),
                    maximum,
                ) {
                    Ok(proposals) => proposals.into(),
                    Err(Error::Solver(_) | Error::HydraulicStep { .. }) if best.is_some() => break,
                    Err(error) => return Err(error),
                };
            }
            let Some(mut proposal) = proposals.pop_front() else {
                break;
            };
            // Re-solving an unchanged integer assignment adds no new search
            // direction. Use the remaining allowance to refine its dispatch.
            if dispatched.contains(&proposal.controls) {
                break;
            }
            dispatched.push(proposal.controls.clone());
            let mut budget = options.clone();
            budget.time_limit =
                (options.time_limit - started.elapsed().as_secs_f64()).min(options.time_limit / 4.);
            if budget.time_limit <= 0. {
                break;
            }
            budget.max_iterations = options.max_iterations.min(200);
            if let Some(previous) = best.as_ref().or(last.as_ref()).or(reference.as_ref())
                && (proposal.grid != previous.grid
                    || proposal.transport_substeps != previous.transport_substeps)
            {
                // Retain the hydraulic resolution across changes in commitment.
                // The proposed flows still initialize each nonlinear dispatch.
                proposal = proposal.on_time(&previous.grid, &previous.time)?;
                proposal.transport_substeps = previous.transport_substeps;
                proposal.transport_substeps = previous.transport_substeps;
            }
            let physical_start = if initial.is_some() && dispatched.len() == 1 {
                best.as_ref()
                    .or(reference.as_ref())
                    .map(|s| crate::commitment::Proposal::from_schedule(self, s))
                    .transpose()?
                    .filter(|p| p.controls == proposal.controls)
            } else {
                None
            };
            let result = match self.dispatch(
                proposal.controls.clone(),
                physical_start.as_ref().or(Some(&proposal)),
                &budget,
                backend,
                deadline,
            ) {
                Ok(result) => result,
                Err(error @ Error::Solver(_)) => {
                    dispatch_error = Some(error);
                    excluded.push(proposal.controls);
                    continue;
                }
                Err(error) => return Err(error),
            };
            if result.validation.feasible {
                if let Some(incumbent) = best {
                    if result.objective <= incumbent.objective {
                        return Ok(incumbent);
                    }
                    improved_commitment = true;
                }
                best = Some(result.clone());
                proposals.clear();
            } else {
                // This excludes a failed local trial only from this proposal
                // search; it is not a proof that the assignment is infeasible.
                excluded.push(proposal.controls.clone());
            }
            last = Some(result);
        }
        // An infeasible linearization does not prove nonlinear infeasibility.
        // If every discrete control is prescribed, solve those equations directly.
        if best.is_none() && last.is_none() {
            let unit_on = self
                .case
                .system
                .units
                .iter()
                .enumerate()
                .map(|(g, u)| {
                    self.operating.units[g]
                        .iter()
                        .enumerate()
                        .map(|(t, interval)| {
                            self.case()
                                .commitment
                                .get(&u.name)
                                .map(|on| on[t])
                                .or(interval.forced)
                        })
                        .collect::<Option<Vec<_>>>()
                })
                .collect::<Option<Vec<_>>>();
            let gate_position = self
                .operating
                .tunnels
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|interval| (interval.positions.len() == 1).then_some(0))
                        .collect::<Option<Vec<_>>>()
                })
                .collect::<Option<Vec<_>>>();
            if let (Some(unit_on), Some(gate_position)) = (unit_on, gate_position)
                && self.observations.domains.is_empty()
            {
                let mut budget = options.clone();
                budget.time_limit -= started.elapsed().as_secs_f64();
                if budget.time_limit > 0. {
                    return self.dispatch(
                        crate::commitment::DiscreteControls {
                            unit_on,
                            gate_position,
                            river_on: vec![],
                        },
                        None,
                        &budget,
                        backend,
                        deadline,
                    );
                }
            }
        }
        let result = best.or(last).or(reference).ok_or_else(|| {
            dispatch_error.unwrap_or_else(|| {
                Error::Solver("no nonlinear dispatch point found within the time allowance".into())
            })
        })?;
        // A search that has improved an independently verified schedule
        // returns that schedule when the discrete search ends. Reserve the
        // final continuous refinement for a lone feasible assignment.
        if improved_commitment {
            return Ok(result);
        }
        let remaining = options.time_limit - started.elapsed().as_secs_f64();
        if remaining > 0.01 {
            let start = crate::commitment::Proposal::from_schedule(self, &result)?;
            let mut budget = options.clone();
            budget.time_limit = remaining;
            let refined = match self.dispatch(
                start.controls.clone(),
                Some(&start),
                &budget,
                backend,
                deadline,
            ) {
                Ok(refined) => refined,
                Err(Error::Solver(_) | Error::HydraulicStep { .. })
                    if result.validation.feasible =>
                {
                    return Ok(result);
                }
                Err(error) => return Err(error),
            };
            if refined.validation.feasible
                && (!result.validation.feasible || refined.objective >= result.objective)
            {
                return Ok(refined);
            }
        }
        Ok(result)
    }
}

impl SchedulingProblem<'_> {
    fn dispatch(
        &self,
        controls: crate::commitment::DiscreteControls,
        start: Option<&crate::commitment::Proposal>,
        options: &SolveOptions,
        backend: Backend,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let started = Instant::now();
        // Start optimization on a smaller mesh by merging adjacent hydraulic
        // steps within each operating interval. Accuracy is established later
        // by the same independent refinement used for every schedule.
        let mut mesh = start
            .filter(|p| {
                p.time != self.layout.schedule_time(&self.topology)
                    || p.transport_substeps != self.routing.transport_substeps
            })
            .map(|p| {
                let mut grids = p.time.component_grids();
                for grid in &mut grids {
                    let mesh = crate::time_discretization::TimeDiscretization::new(
                        &self.case().grid,
                        grid,
                    )?;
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
                    .map(|s| crate::commitment::Proposal::from_schedule(problem, s))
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
                        backend,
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
                        backend,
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
                warm = Some(crate::commitment::Proposal::from_schedule(
                    problem, &result,
                )?);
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
                let point = crate::commitment::Proposal::from_schedule(problem, &result)?;
                // Revenue solves yield checkpoints while time remains to
                // reconstruct their controls and restore finer-grid feasibility.
                budget.time_limit /= 2.;
                current = match problem.dispatch_with_objective(
                    controls.clone(),
                    Some(&point),
                    &budget,
                    backend,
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
                    *grid = crate::time_integration::bisect(grid);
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
            warm = Some(crate::commitment::Proposal::from_schedule(
                problem, initial,
            )?);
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
        choices: &crate::commitment::DiscreteControls,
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
                        && crate::commitment::Proposal::from_schedule(self, &s)?.controls
                            == *choices =>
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

    fn dispatch_with_objective(
        &self,
        controls: crate::commitment::DiscreteControls,
        start: Option<&crate::commitment::Proposal>,
        options: &SolveOptions,
        backend: Backend,
        objective: DispatchObjective,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let started = Instant::now();
        let initial = start
            .map(|s| crate::dispatch::DispatchInitial::new(self, s))
            .transpose()?;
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
        let mut best_trial: Option<Schedule> = None;
        loop {
            let mut budget = options.clone();
            budget.time_limit -= started.elapsed().as_secs_f64();
            if budget.time_limit <= 0. {
                return best_trial.or(last).ok_or_else(|| Error::Solver(
                    "nonlinear dispatch exceeded its time allowance before producing a trial point".into()));
            }
            deadline.check()?;
            let result = self.dispatch_on_points(
                controls.clone(),
                warm.as_ref().or(start),
                &points,
                &budget,
                backend,
                objective,
                deadline,
            )?;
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
                return Ok(result);
            }
            if options.time_limit - started.elapsed().as_secs_f64() <= 0.01 {
                return Ok(best_trial.unwrap_or(result));
            }
            let Some(refined) = points.with_violations(self, &result)? else {
                return Ok(best_trial.unwrap_or(result));
            };
            points = refined;
            warm = Some(crate::commitment::Proposal::from_schedule(self, &result)?);
            last = Some(result);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn dispatch_on_points(
        &self,
        controls: crate::commitment::DiscreteControls,
        start: Option<&crate::commitment::Proposal>,
        points: &crate::operating_points::OperatingPoints,
        options: &SolveOptions,
        backend: Backend,
        objective: DispatchObjective,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        deadline.check()?;
        let crate::dispatch::Dispatch { problem, variables } =
            build_dispatch(self, &controls, start, points, objective, backend, deadline)?;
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
                self.reconstruct_iterate(&variables, &controls, x, options.tolerance, deadline)
                && schedule.validation.feasible
                && (controls.river_on.is_empty()
                    || crate::commitment::Proposal::from_schedule(self, &schedule)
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
        let point = nlp::solve(problem, &budget, backend, termination, Some(&mut check))?;
        let mut schedule = match (verified, termination) {
            (Some(s), nlp::Termination::Feasibility) => s,
            (best, _) => {
                match self.reconstruct_iterate(
                    &variables,
                    &controls,
                    &point.x,
                    options.tolerance,
                    deadline,
                ) {
                    Ok(s)
                        if s.validation.feasible
                            && best.as_ref().is_none_or(|b| s.objective >= b.objective) =>
                    {
                        s
                    }
                    Ok(s) => best.unwrap_or(s),
                    Err(error) => best.ok_or(error)?,
                }
            }
        };
        schedule.solver_status = Some(point.status);
        schedule.iterations = point.iterations;
        Ok(schedule)
    }

    fn reconstruct_iterate(
        &self,
        dispatch: &crate::dispatch::DispatchVariables,
        controls: &crate::commitment::DiscreteControls,
        x: &[f64],
        tolerance: f64,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        deadline.check()?;
        let (case, routing) = (self.case(), &self.routing);
        let layout = &self.layout;
        let river_mesh = |r| layout.outlet(r).unwrap_or_else(|| layout.river_base());
        // Project only solver-sized bound roundoff in the physical controls.
        // Independent reconstruction then checks all equations and restrictions.
        let roundoff_to_bounds = |x: f64, bounds: crate::Bounds, scale: f64| {
            if x >= bounds.min - tolerance * scale && x <= bounds.max + tolerance * scale {
                x.clamp(bounds.min, bounds.max)
            } else {
                x
            }
        };
        let unit_flow: Vec<Vec<f64>> = dispatch
            .flow
            .iter()
            .enumerate()
            .map(|(g, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, i)| {
                        if controls.unit_on[g][layout.unit_flow(g).interval[t]] {
                            roundoff_to_bounds(
                                dispatch.unit_flow_scale[g] * x[i.index()],
                                self.operating.units[g][layout.unit_flow(g).interval[t]].flow,
                                dispatch.unit_flow_scale[g],
                            )
                        } else {
                            0.
                        }
                    })
                    .collect()
            })
            .collect();
        let reserve_capacity = dispatch
            .reserve_capacity
            .as_ref()
            .map(|ids| crate::reserves::read_capacity(ids, |id| x[id.index()]));
        let tunnel_opening: Vec<Vec<f64>> = self
            .operating
            .tunnels
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, p)| p.positions[controls.gate_position[e][t]].opening)
                    .collect()
            })
            .collect();
        let mut river_opening = vec![vec![0.; case.prices.len()]; case.system.rivers.len()];
        for (k, &river) in routing.outlets.iter().enumerate() {
            river_opening[river] = river_mesh(river)
                .cells
                .iter()
                .enumerate()
                .map(|(t, cells)| {
                    roundoff_to_bounds(
                        x[dispatch.river_opening[k][cells.start].index()],
                        self.operating.river_gate[river][t],
                        1.,
                    )
                })
                .collect();
        }
        let junction_head: Vec<Vec<f64>> = dispatch
            .junction_head
            .iter()
            .map(|row| row.iter().map(|i| 100. * x[i.index()]).collect())
            .collect();
        let nr = case.system.reservoirs.len();
        let nj = case.system.junctions.len();
        let head_guess = if nj == 0 {
            None
        } else {
            let mut head =
                vec![vec![0.; self.mesh.dt.len()]; nr + nj + case.system.boundaries.len()];
            for (j, row) in junction_head.iter().enumerate() {
                head[nr + j] = layout.node(nr + j).project_rates(row, &self.mesh)?;
            }
            Some(crate::HeadGuess {
                grid: self.mesh.grid.clone(),
                head,
            })
        };
        let physical_controls = crate::Controls {
            head_guess,
            reserve_capacity: reserve_capacity.clone(),
            commitment: controls.unit_on.clone(),
            unit_flow: unit_flow
                .iter()
                .enumerate()
                .map(|(g, row)| layout.unit_flow(g).mean_row(row, 0.))
                .collect::<Result<Vec<_>, _>>()?,
            river_opening,
            tunnel_opening,
        };
        // The hydraulic reconstruction needs controls, not the optimizer's
        // storage/flow trajectory. Materialize the latter only when the
        // reconstruction fails, as a point from which restoration may resume.
        match self.reconstruct_before(&physical_controls, deadline) {
            Ok(physical) => return Ok(physical),
            Err(Error::Solver(_) | Error::HydraulicStep { .. } | Error::Input(_)) => {}
            Err(error) => return Err(error),
        }
        let storage = dispatch
            .storage
            .iter()
            .enumerate()
            .map(|(r, row)| {
                let bounds = case.system.reservoirs[r].storage;
                row.iter()
                    .map(|i| bounds.min + (bounds.max - bounds.min) * x[i.index()])
                    .collect()
            })
            .collect();
        let tunnel_flow = dispatch
            .tunnel_flow
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .map(|i| dispatch.tunnel_flow_scale[e] * x[i.index()])
                    .collect()
            })
            .collect();
        let mut schedule = Schedule {
            grid: self.mesh.grid.clone(),
            time: self.layout.schedule_time(&self.topology),
            transport_substeps: self.routing.transport_substeps,
            operating_grid: case.grid.clone(),
            storage,
            unit_flow,
            tunnel_flow,
            tunnel_opening: physical_controls
                .tunnel_opening
                .iter()
                .enumerate()
                .map(|(e, row)| layout.tunnel(e).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            gate_adjustment_cost: 0.,
            reserves: None,
            river_withdrawal: (0..case.system.rivers.len())
                .map(|e| vec![0.; river_mesh(e).dt.len()])
                .collect(),
            river_opening: physical_controls
                .river_opening
                .iter()
                .enumerate()
                .map(|(e, row)| river_mesh(e).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            observed_flow: Vec::new(),
            observed_volume: Vec::new(),
            river_release: Vec::new(),
            river_arrival_volume: Vec::new(),
            river_storage: Vec::new(),
            unit_power: Vec::new(),
            unit_head: Vec::new(),
            plant_flow: Vec::new(),
            plant_power: Vec::new(),
            head: Vec::new(),
            commitment: controls
                .unit_on
                .iter()
                .enumerate()
                .map(|(g, row)| layout.unit_flow(g).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            soft_slacks: vec![],
            soft_penalty_cost: 0.,
            release_shortfall_volume: vec![],
            release_penalty_cost: 0.,
            objective: 0.,
            solver_status: None,
            iterations: 0,
            validation: Validation::default(),
            time_error: None,
        };
        for (k, &river) in routing.outlets.iter().enumerate() {
            schedule.river_withdrawal[river] = dispatch.river_withdrawal[k]
                .iter()
                .map(|i| dispatch.river_flow_scale[river] * x[i.index()])
                .collect();
        }
        let mut schedule = crate::trajectory::evaluate(
            self,
            schedule,
            junction_head,
            reserve_capacity.as_ref(),
            tolerance.max(1e-7),
        )?;
        schedule.validation.feasible = false;
        Ok(schedule)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Boundary, Bounds, Efficiency, HydroSystem, Plant, Reservoir, StorageCurve, Unit};
    use std::collections::BTreeMap;

    fn solve(case: &ScheduleCase, options: &SolveOptions) -> Result<Schedule, Error> {
        SchedulingProblem::new(case)?.solve(options)
    }
    fn solve_with_backend(
        case: &ScheduleCase,
        options: &SolveOptions,
        backend: Backend,
    ) -> Result<Schedule, Error> {
        SchedulingProblem::new(case)?.solve_with_backend(options, backend, None, None)
    }

    fn reservoir_case() -> ScheduleCase {
        ScheduleCase {
            soft_constraints: vec![],
            reserve_groups: vec![],
            flow_requirements: vec![],
            transport_substeps: 1,
            operations: Default::default(),
            system: HydroSystem {
                reservoirs: vec![Reservoir {
                    operation: Default::default(),
                    name: "Lake".into(),
                    storage: Bounds::new(1e6, 4e6),
                    initial_storage: 3e6,
                    level: StorageCurve::Polynomial {
                        reference_volume: 0.,
                        elevation: 40.,
                        slope: 20e-6,
                        curvature: 0.,
                    },
                    water_value: 0.001,
                }],
                boundaries: vec![Boundary {
                    name: "Sea".into(),
                    head: 20.,
                }],
                plants: vec![Plant::new("Station", "Lake", "Sea")],
                units: vec![Unit::new(
                    "Unit",
                    "Station",
                    Bounds::new(5., 20.),
                    Bounds::new(1., 25.),
                    Bounds::new(35., 105.),
                    Efficiency::constant(0.9),
                )],
                ..Default::default()
            },
            grid: vec![0., 1.],
            prices: vec![100.],
            inflows: BTreeMap::new(),
            commitment: BTreeMap::from([("Unit".into(), vec![true])]),
        }
    }

    #[test]
    fn nonlinear_dispatch_couples_distinct_pressure_time_partitions() {
        let mut case = reservoir_case();
        let mut lower = case.system.reservoirs[0].clone();
        lower.name = "Lower".into();
        lower.initial_storage = 2e6;
        lower.water_value = 0.;
        lower.level = StorageCurve::Polynomial {
            reference_volume: 2e6,
            elevation: 20.,
            slope: 1e-6,
            curvature: 0.,
        };
        let mut buffer = lower.clone();
        buffer.name = "Buffer".into();
        buffer.initial_storage = 2.1e6;
        case.system.reservoirs.extend([lower, buffer]);
        case.system.plants[0].target = "Lower".into();
        case.system.tunnels.push(crate::Tunnel::new(
            "Connection",
            "Lower",
            "Buffer",
            30.,
            0.01,
        ));
        let base = SchedulingProblem::new(&case).unwrap();
        let coarse = vec![0., 1.];
        let fine = vec![0., 0.25, 0.5, 0.75, 1.];
        let layout = crate::time_discretization::HydraulicLayout::local(
            &case,
            &base.topology,
            &[coarse, fine.clone()],
        )
        .unwrap();
        let mesh = crate::time_discretization::TimeDiscretization::new(&case.grid, &fine).unwrap();
        let problem = base
            .on_layout_before(mesh, layout, 1, Deadline::default())
            .unwrap();
        let discrete = crate::commitment::DiscreteControls {
            unit_on: vec![vec![true]],
            gate_position: vec![vec![0]],
            river_on: vec![],
        };
        let dispatch = build_dispatch(
            &problem,
            &discrete,
            None,
            &problem.operating_points,
            DispatchObjective::Revenue,
            Backend::Ipopt,
            Deadline::default(),
        )
        .unwrap();
        let result = nlp::solve(
            dispatch.problem,
            &SolveOptions::default(),
            Backend::Ipopt,
            nlp::Termination::Optimality,
            None,
        )
        .unwrap();
        let variables = dispatch.variables;
        let returned = problem
            .reconstruct_iterate(&variables, &discrete, &result.x, 1e-7, Deadline::default())
            .unwrap();
        assert!(returned.validation.feasible, "{:?}", returned.validation);
        let discharge = result.x[variables.flow[0][0].index()] * variables.unit_flow_scale[0];
        assert!(
            (discharge - 20.).abs() < 1e-3,
            "discharge={discharge}, status={}",
            result.status
        );
        let controls = crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![discharge]],
            tunnel_opening: vec![vec![1.]],
            river_opening: vec![],
        };
        let physical = problem
            .reconstruct_layout(
                &controls,
                &problem.layout,
                &problem.routing,
                Deadline::default(),
            )
            .unwrap();
        for (r, row) in variables.storage.iter().enumerate() {
            let spec = &case.system.reservoirs[r];
            for (t, variable) in row.iter().enumerate() {
                let volume = spec.storage.min
                    + (spec.storage.max - spec.storage.min) * result.x[variable.index()];
                assert!(
                    (volume - physical.storage[r][t]).abs() < 0.1,
                    "reservoir {r}, time {t}: {volume} vs {}",
                    physical.storage[r][t]
                );
            }
        }
        for (t, variable) in variables.tunnel_flow[0].iter().enumerate() {
            let q = result.x[variable.index()] * variables.tunnel_flow_scale[0];
            assert!(
                (q - physical.columns[problem.routing.columns.tunnels[0].start + t]).abs() < 1e-5
            );
        }
        // Reserve activation uses the plant's head-overlap cells, while the
        // scheduled adjustable discharge stays on the operating interval.
        let mut reserve_case = case.clone();
        reserve_case.system.units[0].reserve.up_energy = Some(2.);
        reserve_case.system.units[0].reserve.down_energy = Some(2.);
        reserve_case.reserve_groups.push(crate::ReserveGroup {
            name: "Regulation".into(),
            units: vec!["Unit".into()],
            up_requirement: 1.,
            down_requirement: 0.,
            up_price: 0.,
            down_price: 0.,
            up_max: Some(1.),
            down_max: Some(0.),
            shortfall_cost: None,
            response_hours: 0.25,
            activation_hours: 1.,
        });
        let reserve_base = SchedulingProblem::new(&reserve_case).unwrap();
        let reserve_problem = reserve_base
            .on_components_before(&[vec![0., 1.], fine], 1, Deadline::default())
            .unwrap();
        let local = reserve_problem
            .dispatch_with_objective(
                discrete,
                None,
                &SolveOptions::default(),
                Backend::Ipopt,
                DispatchObjective::Revenue,
                Deadline::default(),
            )
            .unwrap();
        assert!(local.validation.feasible, "{:?}", local.validation);
        let reserve = local.reserves.as_ref().unwrap();
        assert!((reserve.capacity.up[0][0][0] - 1.).abs() < 1e-6);
        let q = local.unit_flow[0][0];
        assert!(
            reserve.up_flow[0]
                .iter()
                .all(|&rate| rate >= q - 1e-7 && rate <= 20. + 1e-7)
        );
    }

    #[test]
    fn refined_hydraulics_preserve_original_setpoints_ramps_targets_and_energy() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.5, 2.];
        case.prices = vec![80., 160.];
        case.commitment.insert("Unit".into(), vec![true; 2]);
        case.system.units[0].operation.initial_on = true;
        case.system.units[0].operation.initial_flow = Some(5.);
        case.system.units[0].operation.flow_ramp.up = Some(10.);
        case.system.units[0].operation.startup_cost = 100.;
        case.operations.push(crate::OperationalSeries {
            object: crate::Object::Unit("Unit".into()),
            attribute: crate::Attribute::Discharge,
            times: vec![0., 0.5],
            values: vec![5., 15.],
        });
        case.soft_constraints.push(crate::SoftConstraint {
            name: "Final storage".into(),
            target: crate::SoftTarget::Storage {
                reservoir: "Lake".into(),
                time: 2.,
            },
            lower: Some(crate::PenaltyLimit {
                value: 3e6,
                allowance: 1e5,
                cost: 0.001,
            }),
            upper: None,
        });
        case.soft_constraints.push(crate::SoftConstraint {
            name: "Mean power".into(),
            target: crate::SoftTarget::UnitPower {
                unit: "Unit".into(),
                start_time: 0.,
                end_time: 2.,
            },
            lower: Some(crate::PenaltyLimit {
                value: 10.,
                allowance: 10.,
                cost: 2.,
            }),
            upper: None,
        });
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true; 2]],
            unit_flow: vec![vec![5., 15.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        };
        let p = SchedulingProblem::new(&case).unwrap();
        let coarse = p.reconstruct(&controls).unwrap();
        let fine = p
            .on_mesh(
                &[0., 0.125, 0.5, 0.75, 1.5, 2.],
                p.routing.transport_substeps,
            )
            .unwrap()
            .reconstruct(&controls)
            .unwrap();
        assert!(coarse.validation.feasible, "{:?}", coarse.validation);
        assert!(fine.validation.feasible, "{:?}", fine.validation);
        assert!((coarse.objective - fine.objective).abs() < 1e-7);
        assert!((fine.storage[0].last().unwrap() - (3e6 - 90000.)).abs() < 1e-7);
        for (a, b) in coarse
            .net_power(&case)
            .unwrap()
            .iter()
            .zip(fine.net_power(&case).unwrap())
        {
            assert!((a - b).abs() < 1e-9);
        }
        for (a, b) in coarse.soft_slacks.iter().zip(&fine.soft_slacks) {
            assert!(
                (a.lower - b.lower).abs() < 1e-8 && (a.penalty_cost - b.penalty_cost).abs() < 1e-8
            );
        }
        assert_eq!(fine.controls().unwrap().unit_flow, controls.unit_flow);
        case.system.units[0].operation.flow_ramp.up = Some(9.);
        let p = SchedulingProblem::new(&case).unwrap();
        let invalid = p
            .on_mesh(&fine.grid, p.routing.transport_substeps)
            .unwrap()
            .reconstruct(&controls)
            .unwrap();
        assert!(!invalid.validation.feasible);
    }

    #[test]
    fn mean_power_setpoint_integrates_nonlinear_conversion_on_unequal_steps() {
        let mut case = reservoir_case();
        let reservoir = &mut case.system.reservoirs[0];
        reservoir.storage = Bounds::new(0., 100_000.);
        reservoir.initial_storage = 72_000.;
        reservoir.water_value = 0.;
        reservoir.level = StorageCurve::Polynomial {
            reference_volume: 72_000.,
            elevation: 120.,
            slope: 0.001,
            curvature: 0.,
        };
        let unit = &mut case.system.units[0];
        unit.head = Bounds::new(1., 150.);
        unit.efficiency = Efficiency::Quadratic {
            peak: 0.95,
            best_flow: 10.,
            flow_curvature: 0.,
            best_head: 80.,
            head_curvature: 0.0001,
        };
        let grid = [0., 0.2, 0.55, 1.];
        let desired: f64 = grid
            .windows(2)
            .map(|w| {
                let head = 100. - 36. * (w[0] + w[1]) / 2.;
                (w[1] - w[0]) * unit.power(10., head).unwrap()
            })
            .sum();
        case.operations.push(crate::OperationalSeries {
            object: crate::Object::Unit("Unit".into()),
            attribute: crate::Attribute::Power,
            times: vec![0.],
            values: vec![desired],
        });
        let problem = SchedulingProblem::new(&case).unwrap();
        let fine = problem.on_mesh(&grid, 1).unwrap();
        let start = fine
            .reconstruct(&crate::Controls {
                head_guess: None,
                reserve_capacity: None,
                commitment: vec![vec![true]],
                unit_flow: vec![vec![9.]],
                river_opening: vec![],
                tunnel_opening: vec![],
            })
            .unwrap();
        assert!(!start.validation.feasible);
        let proposal = crate::commitment::Proposal::from_schedule(&fine, &start).unwrap();
        let result = fine
            .dispatch_on_points(
                proposal.controls.clone(),
                Some(&proposal),
                &fine.operating_points,
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
                Backend::Ipopt,
                DispatchObjective::Revenue,
                Deadline::default(),
            )
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        assert!((result.controls().unwrap().unit_flow[0][0] - 10.).abs() < 1e-5);
        assert!((result.objective - desired * 100.).abs() < 1e-4);
    }

    #[test]
    fn refined_dispatch_holds_discharge_and_charges_startup_once() {
        let mut case = reservoir_case();
        case.grid = vec![0., 1., 2.];
        case.prices = vec![50., 100.];
        case.commitment.insert("Unit".into(), vec![false, true]);
        case.system.units[0].startup_gross_head_min = Some(79.9);
        case.system.units[0].operation.startup_cost = 123.;
        // Running flow is ten m³/s. Head decreases from 80 to 79.28 m,
        // so the original interval's requested power is its integrated mean.
        let expected_power = 0.00981 * 10. * 0.9 * (80. - 0.72 / 2.);
        case.operations.push(crate::OperationalSeries {
            object: crate::Object::Unit("Unit".into()),
            attribute: crate::Attribute::Power,
            times: vec![0., 1.],
            values: vec![0., expected_power],
        });
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![false, true]],
            unit_flow: vec![vec![0., 10.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        };
        let p = SchedulingProblem::new(&case).unwrap();
        let fine = p
            .on_mesh(&[0., 0.3, 1., 1.2, 1.5, 2.], p.routing.transport_substeps)
            .unwrap();
        let result = fine
            .refine(
                &controls,
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        for &q in &result.unit_flow[0][2..] {
            assert!((q - 10.).abs() < 1e-5);
        }
        let power = result.net_power(&case).unwrap();
        assert!(power[0].abs() < 1e-8 && (power[1] - expected_power).abs() < 1e-6);
        assert!((result.unit_power[0][2] - result.unit_power[0][4]).abs() > 0.01);
        let expected = expected_power * 100. - 123. - 36.;
        assert!(
            (result.objective - expected).abs() < 1e-4,
            "{} vs {expected}",
            result.objective
        );
        let replay = fine.reconstruct(&result.controls().unwrap()).unwrap();
        assert!(replay.validation.feasible, "{:?}", replay.validation);
        assert!((replay.objective - result.objective).abs() < 1e-7);
    }

    #[test]
    fn fixed_speed_pump_flows_follow_each_hydraulic_step_without_new_controls() {
        let mut case = reservoir_case();
        case.system.plants[0].source = "Sea".into();
        case.system.plants[0].target = "Lake".into();
        let pump = &mut case.system.units[0];
        pump.mode = crate::UnitMode::Pump;
        pump.head = Bounds::new(60., 100.);
        pump.flow = Bounds::new(8., 12.);
        pump.pump_characteristic = Some(
            crate::PumpCharacteristic::new(
                vec![60., 80., 100.],
                vec![11., 10., 9.],
                vec![0.85; 3],
                crate::Extrapolation::Error,
            )
            .unwrap(),
        );
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![10.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        };
        let p = SchedulingProblem::new(&case).unwrap();
        let fine = p
            .on_mesh(&[0., 0.1, 0.4, 1.], p.routing.transport_substeps)
            .unwrap();
        let result = fine
            .refine(
                &controls,
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        let mut storage = 3e6;
        for (t, w) in result.grid.windows(2).enumerate() {
            let h0 = 20. + 20e-6 * storage;
            let q = (14. - 0.05 * h0) / (1. + 0.05 * 20e-6 * 3600. * (w[1] - w[0]) / 2.);
            assert!((result.unit_flow[0][t] - q).abs() < 1e-6);
            storage += q * 3600. * (w[1] - w[0]);
            assert!((result.storage[0][t + 1] - storage).abs() < 1e-5);
        }
        assert!((result.unit_flow[0][0] - result.unit_flow[0][2]).abs() > 0.01);
        assert!(result.objective < 0.);
    }

    #[test]
    fn refined_dispatch_restores_feasibility_in_a_small_reservoir_with_delayed_arrivals() {
        let mut case = delayed_forebay_case();
        case.system.reservoirs[1].level = StorageCurve::Table(
            crate::TableCurve::new(vec![0., 400., 600., 1000.], vec![45., 48., 51., 55.]).unwrap(),
        );
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true; 2]; 2],
            unit_flow: vec![vec![20.; 2], vec![10.; 2]],
            river_opening: vec![vec![0.; 2]],
            tunnel_opening: vec![],
        };
        let p = SchedulingProblem::new(&case).unwrap();
        let fine = p
            .on_mesh(
                &[0., 0.1, 0.5, 0.75, 1., 1.25, 1.5],
                p.routing.transport_substeps,
            )
            .unwrap();
        let initial = fine.reconstruct(&controls).unwrap();
        assert!(!initial.validation.feasible);
        let result = fine
            .refine(
                &controls,
                &SolveOptions {
                    time_limit: 4.,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        assert!(
            result.storage[1]
                .iter()
                .all(|v| (-1e-4..=1000.0001).contains(v))
        );
        let held = fine
            .mesh
            .hold(&result.controls().unwrap().unit_flow)
            .unwrap();
        for (row, expected) in result.unit_flow.iter().zip(held) {
            for (q, value) in row.iter().zip(expected) {
                assert!((q - value).abs() < 1e-9);
            }
        }
        let replay = fine.reconstruct(&result.controls().unwrap()).unwrap();
        assert!(replay.validation.feasible, "{:?}", replay.validation);
        assert!((replay.objective - result.objective).abs() < 1e-6);
    }

    #[test]
    fn moving_storage_knot_constraints_limit_actual_peak_generation() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.05];
        case.prices = vec![100.];
        let upper = &mut case.system.reservoirs[0];
        upper.storage = Bounds::new(0., 1000.);
        upper.initial_storage = 1000.;
        upper.water_value = 0.;
        upper.level = StorageCurve::Table(
            crate::TableCurve::new(vec![0., 600., 1000.], vec![30., 90., 92.]).unwrap(),
        );
        case.system.reservoirs.push(Reservoir {
            name: "Lower lake".into(),
            storage: Bounds::new(0., 1000.),
            initial_storage: 1000.,
            water_value: 0.,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 20.,
                slope: 0.03,
                curvature: 0.,
            },
            operation: Default::default(),
        });
        case.system.plants[0].target = "Lower lake".into();
        case.system
            .plants
            .push(Plant::new("Lower station", "Lower lake", "Sea"));
        let unit = &mut case.system.units[0];
        unit.flow = Bounds::new(2., 5.);
        unit.power = Bounds::new(0., 1.6);
        unit.head = Bounds::new(1., 100.);
        case.system.units.push(Unit::new(
            "Lower unit",
            "Lower station",
            Bounds::new(6., 6.),
            Bounds::new(0., 10.),
            Bounds::new(1., 100.),
            Efficiency::constant(0.9),
        ));
        case.commitment.insert("Lower unit".into(), vec![true]);
        let mut controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]; 2],
            unit_flow: vec![vec![4.2], vec![6.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        };
        let p = SchedulingProblem::new(&case).unwrap();
        // Both interval endpoints obey the upper machine's power limit, but
        // its working head peaks when the upper storage crosses 600 m³.
        let physical = p.reconstruct(&controls).unwrap();
        for k in [0, physical.grid.len() - 1] {
            let head = case.system.reservoirs[0]
                .level
                .level(physical.storage[0][k])
                .unwrap()
                - case.system.reservoirs[1]
                    .level
                    .level(physical.storage[1][k])
                    .unwrap();
            assert!(
                case.system.units[0]
                    .power(controls.unit_flow[0][0], head)
                    .unwrap()
                    < case.system.units[0].power.max
            );
        }
        assert!(!physical.validation.feasible);
        controls.unit_flow[0][0] = 3.;
        let result = p
            .refine(
                &controls,
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        let q = result.controls().unwrap().unit_flow[0][0];
        // At the moving crossing, t=400/Q seconds and Q*H=28Q+72.
        let optimum = (1.6 / (0.00981 * 0.9) - 72.) / 28.;
        let peak_power = 0.00981 * 0.9 * (28. * q + 72.);
        assert!(peak_power <= 1.6 + 1e-6, "{peak_power}");
        assert!((q - optimum).abs() < 1e-3, "Q={q}, expected {optimum}");
        let (fine, error) = p
            .validate_replay(&result, &crate::TimeAccuracy::default())
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
    }

    #[test]
    fn small_reservoir_outlet_converges_to_analytic_decay_with_held_gate() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.5];
        case.prices = vec![0.];
        case.commitment.clear();
        case.system.units.clear();
        case.system.plants.clear();
        let r = &mut case.system.reservoirs[0];
        r.storage = Bounds::new(0., 1000.);
        r.initial_storage = 500.;
        r.water_value = 0.;
        r.level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 10.,
            slope: 0.01,
            curvature: 0.,
        };
        case.system.rivers.push(crate::River {
            name: "Outlet".into(),
            source: "Lake".into(),
            target: "Sea".into(),
            capacity: 5.,
            law: crate::RiverLaw::Level {
                curve: crate::TableCurve::new(vec![10., 20.], vec![0., 1.]).unwrap(),
            },
            gate: Bounds::new(1., 1.),
            operation: Default::default(),
            transport: Default::default(),
            allocation: 1.,
            inflow: 0.,
            water_value: 0.,
            history_grid: vec![],
            history_release: vec![],
        });
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![],
            unit_flow: vec![],
            river_opening: vec![vec![1.]],
            tunnel_opening: vec![],
        };
        let p = SchedulingProblem::new(&case).unwrap();
        let exact = 500. * (-1.8f64).exp();
        let mut previous_error = f64::INFINITY;
        for steps in [1, 2, 4, 8, 16] {
            let grid: Vec<_> = (0..=steps).map(|k| 0.5 * k as f64 / steps as f64).collect();
            let result = p
                .on_mesh(&grid, p.routing.transport_substeps)
                .unwrap()
                .reconstruct(&controls)
                .unwrap();
            assert!(result.validation.feasible, "{:?}", result.validation);
            let (replay, estimate) = p
                .validate_replay(&result, &crate::TimeAccuracy::default())
                .unwrap();
            assert!(replay.validation.feasible, "{:?}", replay.validation);
            assert_eq!(
                replay.controls().unwrap().river_opening,
                controls.river_opening
            );
            if steps == 1 {
                assert!(!estimate.converged());
            }
            if steps == 16 {
                assert!(estimate.converged(), "{estimate:?}");
            }
            let end = *result.storage[0].last().unwrap();
            let error = (end - exact).abs();
            assert!(error < previous_error);
            if steps >= 4 {
                assert!(previous_error / error > 3.5);
            }
            previous_error = error;
            let released: f64 = result.river_release[0]
                .iter()
                .zip(grid.windows(2))
                .map(|(q, w)| 3600. * q * (w[1] - w[0]))
                .sum();
            assert!((released + end - 500.).abs() < 1e-6);
            assert_eq!(
                result.controls().unwrap().river_opening,
                controls.river_opening
            );
        }
        assert!(previous_error < 0.2);
        let optimized = p
            .refine(
                &controls,
                &SolveOptions {
                    time_limit: 2.,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(optimized.validation.feasible, "{:?}", optimized.validation);
        assert!(optimized.time_error.as_ref().unwrap().converged());
        assert!(
            (optimized.storage[0].last().unwrap() - exact).abs() < 1.,
            "end {:?}, exact {exact}, error {:?}",
            optimized.storage[0].last(),
            optimized.time_error
        );
        let (checked, error) = p
            .validate_replay(&optimized, &crate::TimeAccuracy::default())
            .unwrap();
        assert!(checked.validation.feasible && error.converged());
        // The one-hour midpoint equation has negative final storage although
        // the continuous outlet law preserves positivity. Grid error must be
        // resolved before declaring the physical controls infeasible.
        case.grid[1] = 1.;
        let p = SchedulingProblem::new(&case).unwrap();
        assert!(!p.reconstruct(&controls).unwrap().validation.feasible);
        let result = p
            .refine(
                &controls,
                &SolveOptions {
                    time_limit: 3.,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        assert!(result.time_error.as_ref().unwrap().converged());
        let exact = 500. * (-3.6f64).exp();
        assert!((result.storage[0].last().unwrap() - exact).abs() < 1.);
        assert!(result.storage[0].iter().all(|&v| v > 0.));
    }

    #[test]
    fn prepared_problem_can_be_solved_repeatedly_without_changing_inputs() {
        let case = reservoir_case();
        let mut problem = SchedulingProblem::new(&case).unwrap();
        let first = problem.solve(&SolveOptions::default()).unwrap();
        let second = problem.solve(&SolveOptions::default()).unwrap();
        assert!(first.validation.feasible && second.validation.feasible);
        assert!((first.objective - second.objective).abs() < 1e-6);
        assert_eq!(problem.case().system.reservoirs[0].initial_storage, 3e6);
    }

    #[test]
    fn preparation_rejects_invalid_physical_data_before_solving() {
        let mut case = reservoir_case();
        case.system.reservoirs[0].initial_storage = -1.;
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
    }

    #[test]
    fn elapsed_time_and_discharge_ramps_are_enforced_on_unequal_intervals() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.5, 1.5, 3.];
        case.prices = vec![-100., 200., 200.];
        case.commitment.clear();
        case.system.units[0].operation = crate::UnitOperation {
            initial_on: true,
            initial_duration: 0.,
            minimum_up_time: 1.,
            initial_flow: Some(5.),
            initial_interval_hours: 0.5,
            flow_ramp: crate::RampRates {
                up: Some(2.),
                down: Some(3.),
            },
            ..Default::default()
        };
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(
                &case,
                &SolveOptions {
                    time_limit: 5.,
                    ..Default::default()
                },
                backend,
            )
            .unwrap();
            assert!(result.validation.feasible, "{:?}", result.validation);
            assert_eq!(result.commitment[0], vec![true, true, true]);
            for (&q, expected) in result.unit_flow[0].iter().zip([6., 7.5, 10.]) {
                assert!(
                    (q - expected).abs() < 1e-4,
                    "{backend:?}: {:?}",
                    result.unit_flow
                );
            }
        }
    }

    #[test]
    fn power_ramps_use_nonlinear_generation_and_unequal_interval_midpoints() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.5, 1.5, 3.];
        case.prices = vec![200.; 3];
        case.commitment.clear();
        case.system.units[0].operation = crate::UnitOperation {
            initial_on: true,
            minimum_up_time: 3.,
            initial_power: Some(5.),
            initial_interval_hours: 0.5,
            power_ramp: crate::RampRates {
                up: Some(2.),
                down: Some(3.),
            },
            ..Default::default()
        };
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(
                &case,
                &SolveOptions {
                    time_limit: 5.,
                    ..Default::default()
                },
                backend,
            )
            .unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert_eq!(result.commitment[0], vec![true; 3]);
            for (&power, expected) in result.unit_power[0].iter().zip([6., 7.5, 10.]) {
                assert!(
                    (power - expected).abs() < 1e-4,
                    "{backend:?}: {:?}",
                    result.unit_power
                );
            }
        }
    }

    #[test]
    fn minimum_power_is_allowed_at_startup_and_shutdown_with_zero_normal_ramp() {
        let mut case = reservoir_case();
        case.grid = vec![0., 1., 2.];
        case.prices = vec![200., -100.];
        case.commitment.insert("Unit".into(), vec![true, false]);
        case.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 120.,
            slope: 0.,
            curvature: 0.,
        };
        let unit = &mut case.system.units[0];
        unit.flow.min = 1.;
        unit.power.min = 0.00981 * 100. * 0.9;
        unit.operation.power_ramp = crate::RampRates {
            up: Some(0.),
            down: Some(0.),
        };
        let minimum_power = unit.power.min;
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!((result.unit_power[0][0] - minimum_power).abs() < 1e-6);
            assert!((result.unit_flow[0][0] - 1.).abs() < 1e-6);
            assert_eq!(result.unit_power[0][1], 0.);
        }
    }

    #[test]
    fn historical_output_can_exceed_new_limits_but_transition_must_obey_ramps() {
        let mut case = reservoir_case();
        let unit = &mut case.system.units[0];
        unit.power.max = 8.;
        unit.operation = crate::UnitOperation {
            initial_on: true,
            initial_flow: Some(25.),
            initial_power: Some(15.),
            flow_ramp: crate::RampRates {
                down: Some(20.),
                ..Default::default()
            },
            power_ramp: crate::RampRates {
                // The instantaneous maximum is eight MW; declining head makes
                // the feasible interval average slightly smaller than eight.
                down: Some(7.1),
                ..Default::default()
            },
            ..Default::default()
        };
        let result = solve(&case, &SolveOptions::default()).unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        assert!((7.9..8.).contains(&result.unit_power[0][0]));
        let initial_power = case.system.units[0]
            .power(result.unit_flow[0][0], 80.)
            .unwrap();
        assert!((initial_power - 8.).abs() < 1e-5);
        case.system.units[0].operation.power_ramp.down = Some(6.);
        let result = solve(&case, &SolveOptions::default()).unwrap();
        assert!(!result.validation.feasible);
    }

    #[test]
    fn a_stopped_unit_cannot_supply_nonzero_historical_generation() {
        let mut case = reservoir_case();
        case.system.units[0].operation.initial_power = Some(1.);
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
    }

    #[test]
    fn a_start_requires_remaining_on_through_the_minimum_up_time() {
        let mut case = reservoir_case();
        case.grid = vec![0., 1., 2., 3., 4.];
        case.prices = vec![-100., 200., -100., 200.];
        case.commitment.clear();
        case.system.units[0].operation.minimum_up_time = 2.;
        let result = solve(
            &case,
            &SolveOptions {
                time_limit: 5.,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(result.validation.feasible);
        assert_eq!(result.commitment[0], vec![false, true, true, true]);
        assert!((result.unit_flow[0][2] - 5.).abs() < 1e-4);
    }

    #[test]
    fn initial_down_time_prevents_an_early_start() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.5, 1.5, 3.];
        case.prices = vec![200.; 3];
        case.commitment.clear();
        case.system.units[0].operation.minimum_down_time = 1.5;
        case.system.units[0].operation.initial_duration = 0.5;
        let result = solve(
            &case,
            &SolveOptions {
                time_limit: 5.,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(result.validation.feasible);
        assert_eq!(result.commitment[0], vec![false, false, true]);
    }

    #[test]
    fn shutdown_is_charged_once_and_prescribed_dwell_violations_are_rejected() {
        let mut case = reservoir_case();
        case.commitment.get_mut("Unit").unwrap()[0] = false;
        case.system.units[0].operation.initial_on = true;
        case.system.units[0].operation.shutdown_cost = 137.;
        let result = solve(&case, &SolveOptions::default()).unwrap();
        assert!(result.validation.feasible);
        assert!((result.objective - (-137.)).abs() < 1e-6);
        case.system.units[0].operation.minimum_up_time = 2.;
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
    }

    #[test]
    fn measured_storage_curve_optimizes_across_a_knot_with_exact_energy() {
        let mut case = reservoir_case();
        case.system.reservoirs[0].level = StorageCurve::Table(
            crate::TableCurve::new(vec![1e6, 2_950_000., 3e6, 4e6], vec![60., 99., 102., 110.])
                .unwrap(),
        );
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!((result.unit_flow[0][0] - 20.).abs() < 1e-5);
            let mean = (22000. * (98.56 + 99.) / 2. + 50000. * (99. + 102.) / 2.) / 72000.;
            let expected = 100. * 0.00981 * 20. * 0.9 * (mean - 20.) - 72.;
            assert!((result.head[0][0] - mean).abs() < 1e-6);
            assert!(
                (result.objective - expected).abs() < 0.01,
                "{backend:?}: {} vs {expected}",
                result.objective
            );
            let after = result.storage[0][1];
            let curve = &case.system.reservoirs[0].level;
            let potential_change = curve.potential(3e6).unwrap() - curve.potential(after).unwrap();
            assert!((potential_change - (3e6 - after) * result.head[0][0]).abs() < 1e-5);
        }
    }

    #[test]
    fn measured_storage_curve_handles_no_volume_change_at_a_knot() {
        let mut case = reservoir_case();
        case.system.reservoirs[0].level = StorageCurve::Table(
            crate::TableCurve::new(vec![1e6, 3e6, 4e6], vec![60., 100., 105.]).unwrap(),
        );
        case.commitment.get_mut("Unit").unwrap()[0] = false;
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!((result.storage[0][1] - 3e6).abs() < 0.001);
            assert!((result.head[0][0] - 100.).abs() < 1e-8);
        }
    }

    #[test]
    fn measured_forebay_curve_integrates_the_complete_delayed_storage_path() {
        let mut case = delayed_forebay_case();
        case.system.reservoirs[1].level = StorageCurve::Table(
            crate::TableCurve::new(vec![0., 400., 600., 1000.], vec![45., 48., 51., 55.]).unwrap(),
        );
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            let middle =
                result.storage[1][1] + 1800. * (result.unit_flow[0][0] - result.unit_flow[1][1]);
            assert!((-0.01..=1000.01).contains(&middle));
            let curve = &case.system.reservoirs[1].level;
            let mean = |a: f64, b: f64| {
                if a == b {
                    return curve.trial_level(a);
                }
                let (lo, hi) = (a.min(b), a.max(b));
                let mut knots = vec![lo];
                knots.extend([400., 600.].into_iter().filter(|&v| lo < v && v < hi));
                knots.push(hi);
                knots
                    .windows(2)
                    .map(|w| {
                        (w[1] - w[0]) * (curve.trial_level(w[0]) + curve.trial_level(w[1])) / 2.
                    })
                    .sum::<f64>()
                    / (hi - lo)
            };
            let expected =
                0.5 * (mean(result.storage[1][1], middle) + mean(middle, result.storage[1][2]));
            assert!((result.head[1][1] - expected).abs() < 1e-7);
        }
    }

    #[test]
    fn storage_tables_must_be_monotone_and_cover_the_operating_domain() {
        let mut case = reservoir_case();
        case.system.reservoirs[0].level =
            StorageCurve::Table(crate::TableCurve::new(vec![2e6, 4e6], vec![60., 100.]).unwrap());
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
        case.system.reservoirs[0].level =
            StorageCurve::Table(crate::TableCurve::new(vec![1e6, 4e6], vec![100., 60.]).unwrap());
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
    }

    #[test]
    fn measured_watercourse_optimizes_with_pressure_loops_river_splits_and_commitment() {
        let case: ScheduleCase =
            serde_json::from_str(include_str!("../examples/data/tabulated_cascade.json")).unwrap();
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(
                &case,
                &SolveOptions {
                    time_limit: 5.,
                    ..Default::default()
                },
                backend,
            )
            .unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            // Count every parcel once: in a reservoir or in transit through a reach.
            for t in 0..case.prices.len() {
                let seconds = 3600. * (case.grid[t + 1] - case.grid[t]);
                let stored: f64 = result.storage.iter().map(|row| row[t + 1] - row[t]).sum();
                let in_transit: f64 = result
                    .river_storage
                    .iter()
                    .map(|row| row[t + 1] - row[t])
                    .sum();
                let natural: f64 = case.inflows.values().map(|row| row[t]).sum();
                let exported = result.unit_flow[2][t];
                assert!((stored + in_transit - seconds * (natural - exported)).abs() < 0.01);
            }
        }
    }

    #[test]
    fn a_table_flat_over_the_operating_range_has_the_correct_constant_head() {
        let mut case = reservoir_case();
        case.system.reservoirs[0].level = StorageCurve::Table(
            crate::TableCurve::new(vec![0., 1e6, 4e6, 5e6], vec![50., 100., 100., 110.]).unwrap(),
        );
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(result.validation.feasible);
            assert_eq!(result.head[0][0], 100.);
            assert!((result.unit_flow[0][0] - 20.).abs() < 1e-5);
            assert!((result.objective - (100. * 0.00981 * 20. * 80. * 0.9 - 72.)).abs() < 0.01);
        }
    }

    #[test]
    fn complete_reservoir_optimization() {
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let case = reservoir_case();
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!(
                (result.unit_flow[0][0] - 20.).abs() < 1e-5,
                "{backend:?}: {:?}",
                result.unit_flow
            );
            assert!((result.storage[0][1] - 2_928_000.).abs() < 0.05);
            let expected_power =
                0.00981 * 20. * 0.9 * (40. + 20e-6 * (3e6 + 2_928_000.) / 2. - 20.);
            let expected = 100. * expected_power + 0.001 * (2_928_000. - 3e6);
            assert!(
                (result.objective - expected).abs() < 0.01,
                "{backend:?}: {} vs {expected}",
                result.objective
            );
        }
    }

    #[test]
    fn off_units_have_exactly_zero_discharge_and_generation() {
        let mut case = reservoir_case();
        case.commitment.get_mut("Unit").unwrap()[0] = false;
        let result = solve(&case, &SolveOptions::default()).unwrap();
        assert!(result.validation.feasible);
        assert_eq!(result.unit_flow[0][0], 0.);
        assert_eq!(result.unit_power[0][0], 0.);
        assert!((result.storage[0][1] - 3e6).abs() < 1e-6);
    }

    #[test]
    fn storage_head_is_energy_consistent_even_for_equal_volumes() {
        let c = StorageCurve::Polynomial {
            reference_volume: 1e6,
            elevation: 75.,
            slope: 2e-5,
            curvature: 1e-11,
        };
        for (a, b) in [(1e6, 2e6), (2e6, 1e6), (1e6, 1e6), (1e6, 1e6 + 1e-5)] {
            let mean = c.mean_level(a, b).unwrap();
            assert!(mean.is_finite());
            if a == b {
                assert_eq!(mean, c.level(a).unwrap());
            } else {
                assert!(
                    ((b - a) * mean - (c.potential(b).unwrap() - c.potential(a).unwrap())).abs()
                        < 1e-7 * (1. + ((b - a) * mean).abs())
                );
            }
        }
    }

    #[test]
    fn cold_commitment_accepts_power_targets_at_the_changing_head() {
        for (power_only, plant_target) in [(false, false), (true, false), (false, true)] {
            let mut case = reservoir_case();
            case.commitment.clear();
            case.system
                .plants
                .push(Plant::new("Other station", "Lake", "Sea"));
            let mut other = case.system.units[0].clone();
            other.name = "Other unit".into();
            other.plant = "Other station".into();
            case.system.units.push(other);
            let flow = if power_only {
                case.inflows.insert("Lake".into(), vec![100.]);
                20.
            } else {
                10.
            };
            let controls = crate::Controls {
                reserve_capacity: None,
                head_guess: None,
                commitment: vec![vec![true], vec![false]],
                unit_flow: vec![vec![flow], vec![0.]],
                river_opening: vec![],
                tunnel_opening: vec![],
            };
            let witness = SchedulingProblem::new(&case)
                .unwrap()
                .reconstruct(&controls)
                .unwrap();
            let target = witness.unit_power[0][0];
            let object = if plant_target {
                crate::Object::Plant("Station".into())
            } else {
                crate::Object::Unit("Unit".into())
            };
            case.operations.push(crate::OperationalSeries {
                object: object.clone(),
                attribute: crate::Attribute::Power,
                times: vec![0.],
                values: vec![target],
            });
            if !power_only {
                case.operations.push(crate::OperationalSeries {
                    object,
                    attribute: crate::Attribute::Discharge,
                    times: vec![0.],
                    values: vec![flow],
                });
            }
            let mut problem = SchedulingProblem::new(&case).unwrap();
            assert!(problem.reconstruct(&controls).unwrap().validation.feasible);
            let result = problem.solve(&SolveOptions::default()).unwrap();
            assert!(result.validation.feasible, "{:?}", result.validation);
            assert!((result.unit_power[0][0] - target).abs() < 1e-6);
            if !power_only {
                assert!((result.unit_flow[0][0] - flow).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn commitment_search_can_improve_on_supplied_controls() {
        let mut case = reservoir_case();
        case.commitment.clear();
        case.prices[0] = -100.;
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![10.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        };
        let mut problem = SchedulingProblem::new(&case).unwrap();
        let initial = problem.reconstruct(&controls).unwrap();
        assert!(initial.validation.feasible);
        let result = problem
            .solve_from(&controls, &SolveOptions::default())
            .unwrap();
        assert!(result.validation.feasible);
        assert!(result.objective > initial.objective);
        assert_eq!(result.controls().unwrap().commitment, vec![vec![false]]);
        assert_eq!(result.unit_flow[0], vec![0.]);
    }

    #[test]
    fn starting_controls_are_checked_against_the_current_case() {
        let mut case = reservoir_case();
        case.commitment.clear();
        let controls = crate::Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![10.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        };
        let options = SolveOptions {
            time_limit: 0.009,
            ..Default::default()
        };
        let feasible = SchedulingProblem::new(&case)
            .unwrap()
            .solve_from(&controls, &options)
            .unwrap();
        assert!(feasible.validation.feasible);
        assert!(feasible.time_error.unwrap().converged());
        case.operations.push(crate::OperationalSeries {
            object: crate::Object::Reservoir("Lake".into()),
            attribute: crate::Attribute::StorageMin,
            times: vec![1.],
            values: vec![3e6],
        });
        let shortfall = SchedulingProblem::new(&case)
            .unwrap()
            .solve_from(&controls, &options)
            .unwrap();
        assert!(!shortfall.validation.feasible);
    }

    #[test]
    fn commitment_can_turn_off_during_negative_prices() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.5, 1.5];
        case.prices = vec![-100., 150.];
        case.commitment.clear();
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(
                &case,
                &SolveOptions {
                    time_limit: 5.,
                    ..Default::default()
                },
                backend,
            )
            .unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert_eq!(result.commitment[0], vec![false, true]);
            assert_eq!(result.unit_flow[0][0], 0.);
            assert!((result.unit_flow[0][1] - 20.).abs() < 1e-5);
        }
    }

    #[test]
    fn pressure_loop_conserves_water_and_handles_reversed_tunnel_orientation() {
        use crate::{Junction, Tunnel};
        let mut case = reservoir_case();
        case.system.junctions.push(Junction {
            name: "Intake".into(),
            head: Bounds::new(25., 120.),
        });
        case.system.plants[0].source = "Intake".into();
        case.system.units[0].head = Bounds::new(1., 120.);
        case.system.tunnels = vec![
            Tunnel {
                name: "Main".into(),
                source: "Lake".into(),
                target: "Intake".into(),
                capacity: 20.,
                loss_factor: 0.1,
                opening: 1.,
                discharge_river: None,
                gate_positions: vec![],
                initial_opening: None,
                gate_adjustment_cost: 0.,
                gate_loss_factor_curve: None,
            },
            Tunnel {
                name: "Parallel".into(),
                source: "Intake".into(),
                target: "Lake".into(),
                capacity: 20.,
                loss_factor: 0.4,
                opening: 1.,
                discharge_river: None,
                gate_positions: vec![],
                initial_opening: None,
                gate_adjustment_cost: 0.,
                gate_loss_factor_curve: None,
            },
        ];
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!((result.unit_flow[0][0] - 20.).abs() < 1e-4);
            let (a, b) = (result.tunnel_flow[0][0], result.tunnel_flow[1][0]);
            assert!(a > 0. && b < 0.);
            assert!((a / (-b) - 2.).abs() < 1e-6);
            assert!((a - b - result.unit_flow[0][0]).abs() < 1e-6);
        }
    }

    #[test]
    fn fixed_water_budget_can_require_flow_through_an_initially_level_tunnel() {
        let mut case = reservoir_case();
        case.commitment.clear();
        case.system.plants[0].source = "Intake".into();
        case.system.junctions.push(crate::Junction {
            name: "Intake".into(),
            head: Bounds::new(25., 175.),
        });
        let mut upper_lake = case.system.reservoirs[0].clone();
        upper_lake.name = "Upper lake".into();
        for (reservoir, head, discharge) in [
            (&mut case.system.reservoirs[0], 100., 5.),
            (&mut upper_lake, 175., 10.),
        ] {
            reservoir.level = StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: head,
                slope: 0.,
                curvature: 0.,
            };
            case.system.tunnels.push(crate::Tunnel::new(
                format!("{} intake", reservoir.name),
                reservoir.name.clone(),
                "Intake",
                20.,
                1.,
            ));
            for attribute in [crate::Attribute::StorageMin, crate::Attribute::StorageMax] {
                case.operations.push(crate::OperationalSeries {
                    object: crate::Object::Reservoir(reservoir.name.clone()),
                    attribute,
                    times: vec![1.],
                    values: vec![reservoir.initial_storage - 3600. * discharge],
                });
            }
        }
        case.system.reservoirs.push(upper_lake);
        let schedule = SchedulingProblem::new(&case)
            .unwrap()
            .solve(&SolveOptions::default())
            .unwrap();
        assert!(schedule.validation.feasible, "{:?}", schedule.validation);
        assert!((schedule.unit_flow[0][0] - 15.).abs() < 1e-6);
        assert!((schedule.tunnel_flow[0][0] - 5.).abs() < 1e-6);
        assert!((schedule.tunnel_flow[1][0] - 10.).abs() < 1e-6);
        assert!((schedule.head[2][0] - 75.).abs() < 1e-6);
    }

    #[test]
    fn small_reservoir_couples_two_plants_without_small_time_steps() {
        let mut case = reservoir_case();
        case.system.reservoirs.push(Reservoir {
            operation: Default::default(),
            name: "Forebay".into(),
            storage: Bounds::new(0., 1000.),
            initial_storage: 500.,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 45.,
                slope: 0.01,
                curvature: 0.,
            },
            water_value: 0.,
        });
        case.system.plants[0].target = "Forebay".into();
        case.system.units[0].head = Bounds::new(1., 120.);
        let mut downstream = case.system.units[0].clone();
        downstream.name = "Downstream".into();
        downstream.plant = "Downstream".into();
        case.system
            .plants
            .push(Plant::new("Downstream", "Forebay", "Sea"));
        case.system.units.push(downstream);
        case.grid = vec![0., 1., 3.];
        case.prices = vec![30., 150.];
        case.commitment = BTreeMap::from([
            ("Unit".into(), vec![true, true]),
            ("Downstream".into(), vec![true, true]),
        ]);
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            for (t, dt) in [1., 2.].iter().enumerate() {
                let change = 3600. * dt * (result.unit_flow[0][t] - result.unit_flow[1][t]);
                assert!((change - (result.storage[1][t + 1] - result.storage[1][t])).abs() < 0.005);
            }
        }
    }

    fn delayed_forebay_case() -> ScheduleCase {
        let mut case = reservoir_case();
        case.system.reservoirs.push(Reservoir {
            operation: Default::default(),
            name: "Forebay".into(),
            storage: Bounds::new(0., 1000.),
            initial_storage: 500.,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 45.,
                slope: 0.01,
                curvature: 0.,
            },
            water_value: 0.,
        });
        case.system.boundaries.push(Boundary {
            name: "Tailwater".into(),
            head: 60.,
        });
        case.system.plants[0].target = "Tailwater".into();
        case.system.units[0].head = Bounds::new(1., 120.);
        case.system.plants[0].discharge_river = Some("River".into());
        let mut lower = case.system.units[0].clone();
        lower.name = "Lower".into();
        lower.plant = "Downstream".into();
        case.system
            .plants
            .push(Plant::new("Downstream", "Forebay", "Sea"));
        case.system.units.push(lower);
        let mut river = crate::River {
            operation: Default::default(),
            law: Default::default(),
            gate: Bounds::new(0., 1.),
            name: "River".into(),
            source: "Outfall".into(),
            target: "Forebay".into(),
            transport: crate::RiverTransport::Fixed { delay: 0.5 },
            capacity: 30.,
            allocation: 1.,
            inflow: 0.,
            water_value: 0.,
            history_grid: Vec::new(),
            history_release: Vec::new(),
        };
        river.history_grid = vec![-1., 0.];
        river.history_release = vec![5.];
        case.system.rivers.push(river);
        case.grid = vec![0., 0.5, 1.5];
        case.prices = vec![-100., 150.];
        case.commitment = BTreeMap::from([
            ("Unit".into(), vec![true, true]),
            ("Lower".into(), vec![true, true]),
        ]);
        case
    }

    #[test]
    fn delayed_outfall_optimization_respects_small_reservoir_between_control_times() {
        let case = delayed_forebay_case();
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!((result.river_arrival_volume[0][0] - 9000.).abs() < 0.01);
            // Within the second interval the arrival changes at hour 1.0.
            let middle =
                result.storage[1][1] + 1800. * (result.unit_flow[0][0] - result.unit_flow[1][1]);
            assert!(
                (-0.01..=1000.01).contains(&middle),
                "{backend:?}: middle storage {middle}"
            );
            let mean_volume = (result.storage[1][1] + 2. * middle + result.storage[1][2]) / 4.;
            assert!((result.head[1][1] - (45. + 0.01 * mean_volume)).abs() < 1e-8);
            for t in 0..case.prices.len() {
                let seconds = 3600. * (case.grid[t + 1] - case.grid[t]);
                let change = result.river_arrival_volume[0][t] - seconds * result.unit_flow[1][t];
                assert!((result.storage[1][t + 1] - result.storage[1][t] - change).abs() < 0.01);
            }
        }
    }

    #[test]
    fn endpoint_balance_cannot_hide_overflow_between_control_times() {
        let mut case = delayed_forebay_case();
        case.grid = vec![0., 1.];
        case.prices = vec![100.];
        case.system.rivers[0].history_release = vec![20.];
        case.commitment =
            BTreeMap::from([("Unit".into(), vec![false]), ("Lower".into(), vec![true])]);
        let result = solve(
            &case,
            &SolveOptions {
                max_iterations: 100,
                ..Default::default()
            },
        )
        .unwrap();
        // Half an hour of 20 m³/s followed by zero cannot be buffered in 1000 m³
        // with a single constant downstream flow, although endpoint balance can.
        assert!(!result.validation.feasible);
    }

    #[test]
    fn commitment_search_includes_delayed_water_and_river_inventory() {
        let mut case = delayed_forebay_case();
        case.commitment.clear();
        let result = solve(
            &case,
            &SolveOptions {
                time_limit: 5.,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        // In-flight water forces the downstream unit on in the first interval.
        assert!(result.commitment[1][0]);
        let releases: f64 = result.unit_flow[0]
            .iter()
            .enumerate()
            .map(|(t, q)| q * 3600. * (case.grid[t + 1] - case.grid[t]))
            .sum();
        let arrivals: f64 = result.river_arrival_volume[0].iter().sum();
        assert!(
            (result.river_storage[0][0] + releases - arrivals - result.river_storage[0][2]).abs()
                < 0.01
        );
    }

    #[test]
    fn constant_turbine_tables_match_analytic_generation_with_changing_head_and_losses() {
        let mut case = reservoir_case();
        case.grid = vec![0., 0.5, 1.5, 3.];
        case.prices = vec![-100., 200., 100.];
        case.commitment.insert("Unit".into(), vec![true; 3]);
        case.system.units[0].loss_factor = 0.005;
        for backend in [Backend::Ipopt, Backend::Pounce] {
            case.system.units[0].efficiency = Efficiency::constant(0.9);
            let analytic = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            let unit = &mut case.system.units[0];
            unit.efficiency = Efficiency::Table(
                crate::TurbineTable::new(
                    vec![unit.head.min, unit.head.max],
                    vec![
                        crate::TableCurve::new(vec![5., 12., 20.], vec![0.9; 3]).unwrap(),
                        crate::TableCurve::new(vec![5., 9., 15., 20.], vec![0.9; 4]).unwrap(),
                    ],
                    vec![unit.flow; 2],
                    crate::TurbineOptions {
                        interpolation: crate::DischargeInterpolation::Pchip,
                        ..Default::default()
                    },
                )
                .unwrap(),
            );
            let tabulated = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                analytic.validation.feasible && tabulated.validation.feasible,
                "{backend:?}: {:?}",
                tabulated.validation
            );
            assert!(
                (tabulated.objective - analytic.objective).abs()
                    < 1e-8 * analytic.objective.abs().max(1.),
                "{backend:?}: analytic {}, table {}, flows {:?} {:?}, iterations {} {}, status {:?} {:?}",
                analytic.objective,
                tabulated.objective,
                analytic.unit_flow,
                tabulated.unit_flow,
                analytic.iterations,
                tabulated.iterations,
                analytic.solver_status,
                tabulated.solver_status
            );
            for (&a, &b) in analytic.unit_flow[0].iter().zip(&tabulated.unit_flow[0]) {
                assert!((a - b).abs() < 1e-5);
            }
        }
    }

    #[test]
    fn measured_turbine_envelope_and_nonlinear_power_ramp_limit_generation() {
        let mut case = reservoir_case();
        case.grid = vec![0., 1., 2.];
        case.prices = vec![100.; 2];
        case.commitment.insert("Unit".into(), vec![true; 2]);
        case.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 120.,
            slope: 0.,
            curvature: 0.,
        };
        let unit = &mut case.system.units[0];
        unit.efficiency = Efficiency::Table(
            crate::TurbineTable::new(
                vec![80., 120.],
                vec![
                    crate::TableCurve::new(vec![5., 12., 20.], vec![0.9; 3]).unwrap(),
                    crate::TableCurve::new(vec![5., 9., 15., 20.], vec![0.9; 4]).unwrap(),
                ],
                vec![Bounds::new(5., 10.), Bounds::new(5., 20.)],
                crate::TurbineOptions::default(),
            )
            .unwrap(),
        );
        unit.head = Bounds::new(80., 120.);
        unit.operation.initial_on = true;
        unit.operation.initial_power = Some(5.);
        unit.operation.power_ramp.up = Some(3.);
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!(
                (result.unit_power[0][0] - 8.).abs() < 1e-5,
                "{backend:?}: {:?}, status {:?}, iterations {}",
                result.unit_power,
                result.solver_status,
                result.iterations
            );
            assert!((result.unit_power[0][1] - 11.).abs() < 1e-5);
        }
        case.system.units[0].operation.power_ramp.up = None;
        let result = solve(&case, &SolveOptions::default()).unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        // At 100 m the linearly interpolated upper discharge is 15 m³/s.
        assert!((result.unit_flow[0][0] - 15.).abs() < 1e-5);
        assert!((result.unit_power[0][0] - 0.00981 * 15. * 100. * 0.9).abs() < 1e-5);
    }

    #[test]
    fn electrical_efficiency_balance_recovers_when_a_trial_shaft_power_has_no_root() {
        let mut case = reservoir_case();
        case.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 120.,
            slope: 0.,
            curvature: 0.,
        };
        case.system.units[0].power = Bounds::new(1., 10.);
        case.system.units[0].generator_efficiency_curve =
            Some(crate::TableCurve::new(vec![0., 10.], vec![0.2, 0.9]).unwrap());
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(
                result.validation.feasible,
                "{backend:?}: {:?}",
                result.validation
            );
            assert!((result.unit_power[0][0] - 10.).abs() < 1e-5);
            assert!((result.unit_flow[0][0] - 10. / (0.00981 * 100. * 0.9 * 0.9)).abs() < 1e-5);
        }
    }

    #[test]
    fn nonlinear_efficiency_can_make_partial_load_optimal() {
        let mut case = reservoir_case();
        case.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 120.,
            slope: 0.,
            curvature: 0.,
        };
        case.system.reservoirs[0].water_value = 0.;
        let unit = &mut case.system.units[0];
        unit.flow = Bounds::new(5., 15.);
        unit.head = Bounds::new(90., 110.);
        unit.efficiency = Efficiency::Quadratic {
            peak: 0.9,
            best_flow: 10.,
            flow_curvature: 0.01,
            best_head: 100.,
            head_curvature: 0.,
        };
        let expected = (0.4 + 0.148_f64.sqrt()) / 0.06;
        for backend in [Backend::Ipopt, Backend::Pounce] {
            let result = solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
            assert!(result.validation.feasible);
            assert!(
                (result.unit_flow[0][0] - expected).abs() < 1e-5,
                "{backend:?}: {:?}",
                result.unit_flow
            );
        }
    }

    #[test]
    fn partial_tunnel_openings_and_gate_resistance_match_hand_calculated_flows() {
        let mut case = reservoir_case();
        case.commitment.insert("Unit".into(), vec![false]);
        case.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 120.,
            slope: 0.,
            curvature: 0.,
        };
        case.system.tunnels = vec![crate::Tunnel {
            name: "Gate".into(),
            source: "Lake".into(),
            target: "Sea".into(),
            capacity: 50.,
            loss_factor: 1.,
            opening: 0.25,
            discharge_river: None,
            gate_positions: vec![],
            initial_opening: None,
            gate_adjustment_cost: 0.,
            gate_loss_factor_curve: None,
        }];
        for backend in [Backend::Ipopt, Backend::Pounce] {
            for tabulated in [false, true] {
                case.system.tunnels[0].gate_loss_factor_curve = if tabulated {
                    Some(crate::TableCurve::new(vec![0., 0.25, 1.], vec![30., 15., 0.]).unwrap())
                } else {
                    None
                };
                for reverse in [false, true] {
                    let tunnel = &mut case.system.tunnels[0];
                    tunnel.source = if reverse { "Sea" } else { "Lake" }.into();
                    tunnel.target = if reverse { "Lake" } else { "Sea" }.into();
                    let result =
                        solve_with_backend(&case, &SolveOptions::default(), backend).unwrap();
                    assert!(
                        result.validation.feasible,
                        "{backend:?}: {:?}",
                        result.validation
                    );
                    // No table: .25 * 100 = Q². Table: 100 = (1 + 15) Q².
                    let magnitude = if tabulated { 2.5 } else { 5. };
                    let signed = if reverse { -magnitude } else { magnitude };
                    assert!((result.tunnel_flow[0][0] - signed).abs() < 1e-6);
                    assert!((result.storage[0][1] - (3e6 - 3600. * magnitude)).abs() < 0.01);
                }
            }
        }
    }

    #[test]
    fn a_small_opening_does_not_hide_pressure_errors_in_validation() {
        let mut case = reservoir_case();
        case.commitment.insert("Unit".into(), vec![false]);
        case.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: 120.,
            slope: 0.,
            curvature: 0.,
        };
        case.system.tunnels = vec![crate::Tunnel {
            name: "Gate".into(),
            source: "Lake".into(),
            target: "Sea".into(),
            capacity: 50.,
            loss_factor: 1.,
            opening: 1e-4,
            discharge_river: None,
            gate_positions: vec![],
            initial_opening: None,
            gate_adjustment_cost: 0.,
            gate_loss_factor_curve: None,
        }];
        let mut problem = SchedulingProblem::new(&case).unwrap();
        let mut result = problem.solve(&SolveOptions::default()).unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        result.tunnel_flow[0][0] += 1e-5;
        result.storage[0][1] -= 3600. * 1e-5;
        let checked = crate::trajectory::evaluate(&problem, result, vec![], None, 1e-7).unwrap();
        assert!(!checked.validation.feasible);
        assert!(checked.validation.water_balance < 1e-8);
        assert!(checked.validation.pressure_balance > 0.01);
    }

    #[test]
    fn closed_gates_ignore_the_pressure_law_even_with_zero_added_resistance() {
        let mut case = reservoir_case();
        case.system.tunnels = vec![crate::Tunnel {
            name: "Closed".into(),
            source: "Lake".into(),
            target: "Sea".into(),
            capacity: 0.,
            loss_factor: 1.,
            opening: 0.,
            discharge_river: None,
            gate_positions: vec![],
            initial_opening: None,
            gate_adjustment_cost: 0.,
            gate_loss_factor_curve: Some(
                crate::TableCurve::new(vec![0., 1.], vec![0., 0.]).unwrap(),
            ),
        }];
        let result = solve(&case, &SolveOptions::default()).unwrap();
        assert!(result.validation.feasible);
        assert_eq!(result.tunnel_flow[0][0], 0.);
        assert!(result.head[0][0] - result.head[1][0] > 70.);
        case.system.tunnels[0].gate_loss_factor_curve =
            Some(crate::TableCurve::new(vec![0., 1.], vec![-1., 0.]).unwrap());
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
        case.system.tunnels[0].gate_loss_factor_curve =
            Some(crate::TableCurve::new(vec![0.1, 1.], vec![2., 0.]).unwrap());
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
    }

    #[test]
    fn a_closed_tunnel_disconnects_pressure_without_equating_heads() {
        let mut case = reservoir_case();
        case.system.tunnels.push(crate::Tunnel {
            name: "Closed".into(),
            source: "Lake".into(),
            target: "Sea".into(),
            capacity: 50.,
            loss_factor: 0.01,
            opening: 0.,
            discharge_river: None,
            gate_positions: vec![],
            initial_opening: None,
            gate_adjustment_cost: 0.,
            gate_loss_factor_curve: None,
        });
        let result = solve(&case, &SolveOptions::default()).unwrap();
        assert!(result.validation.feasible);
        assert_eq!(result.tunnel_flow[0][0], 0.);
        assert!(result.head[0][0] - result.head[1][0] > 70.);
    }

    #[test]
    fn an_interrupted_solve_reports_recomputed_water_balance() {
        let case = reservoir_case();
        let result = solve(
            &case,
            &SolveOptions {
                max_iterations: 0,
                ..Default::default()
            },
        )
        .unwrap();
        let balance = (result.storage[0][1] - case.system.reservoirs[0].initial_storage) / 3600.
            + result.unit_flow[0][0];
        assert!((result.validation.water_balance - balance.abs()).abs() < 1e-9);
        if balance.abs() > 1e-7 {
            assert!(!result.validation.feasible);
        }
    }
}
