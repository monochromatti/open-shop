//! Commitment search, nonlinear dispatch, and adaptive time refinement.

use crate::{
    Error, PreparedProblem, Schedule, SolveOptions,
    deadline::Deadline,
    numerics::time_grid::TimeDiscretization,
    operation::points::OperatingPoints,
    optimization::{
        aggregation::{self, Partition},
        commitment::{self, DiscreteControls, Proposal},
        dispatch::{Dispatch, DispatchInitial, DispatchObjective, build_dispatch},
        nlp,
    },
};
use std::{collections::VecDeque, time::Instant};

#[derive(Clone, Copy, PartialEq)]
enum StartMode {
    Original,
    Aggregated,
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
        let mut physical = self.resolve_controls(
            physical,
            controls,
            &options.time_accuracy,
            Deadline::after(started, options.time_limit * 0.5),
        )?;
        let start = Proposal::from_schedule(self, &physical)?;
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
            deadline,
            StartMode::Original,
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

    fn single_reservoir(&self, source: usize) -> Option<usize> {
        let component = self.layout.component(source);
        let mut lakes = (0..self.case().system.reservoirs.len())
            .filter(|&r| self.layout.component(r) == component);
        let lake = lakes.next()?;
        lakes.next().is_none().then_some(lake)
    }

    fn isolated_forebay(&self, g: usize) -> bool {
        let topology = &self.data.topology;
        let source = topology.unit_nodes[g].0;
        let system = &self.case().system;
        source < system.reservoirs.len()
            && topology.incidence[source].len() == 1
            && topology.tunnel_incidence[source].is_empty()
            && system.units[g].mode == crate::UnitMode::Generate
    }

    /// Estimate a withdrawal trajectory for one reservoir, ignoring other
    /// unmeasured fluxes. If continuing the measured rate would cross a storage
    /// bound, move linearly toward mean inflow. Midpoint sampling preserves
    /// the ramp integral on unequal operating intervals.
    fn withdrawal_guess(&self, source: usize, q: f64, flow: &mut [f64]) {
        flow.fill(q);
        let case = self.case();
        let Some(r) = self.single_reservoir(source) else {
            return;
        };
        let lake = &case.system.reservoirs[r];
        let duration = case.grid[flow.len()] - case.grid[0];
        let mean = case
            .grid
            .windows(2)
            .enumerate()
            .map(|(t, w)| case.inflow(r, t) * (w[1] - w[0]))
            .sum::<f64>()
            / duration;
        if !lake
            .storage
            .contains(lake.initial_storage + 3600. * duration * (mean - q))
        {
            for (v, w) in flow.iter_mut().zip(case.grid.windows(2)) {
                let fraction = ((w[0] - case.grid[0]) + 0.5 * (w[1] - w[0])) / duration;
                *v += fraction * (mean - q);
            }
        }
    }

    /// Extrapolate measured discharges across a dispersed river network.
    /// Reconstruction and independent refinement must verify the entire plan.
    fn continue_releases(&self, options: &SolveOptions, deadline: Deadline) -> Option<Schedule> {
        let case = self.case();
        let system = &case.system;
        let topology = &self.data.topology;
        if !self.routing.has_dispersion || !system.units.iter().any(|u| u.operation.initial_on) {
            return None;
        }
        let nt = case.prices.len();
        let mut unit_flow = vec![vec![0.; nt]; system.units.len()];
        let mut forebays = Vec::new();
        let mut columns = vec![0.; self.routing.primary_columns];
        for (g, unit) in system.units.iter().enumerate() {
            if !unit.operation.initial_on {
                continue;
            }
            let source = topology.unit_nodes[g].0;
            let q = if let Some(q) = unit.operation.initial_flow {
                q
            } else if let Some(e) = topology.unit_outfalls[g] {
                // Only a single direct outfall identifies the machine rate.
                let rate = self.routing.releases[e].rates.first()?;
                let (&col, &weight) = rate.coefficients.first_key_value()?;
                if rate.coefficients.len() != 1 || col != self.routing.columns.units[g].start {
                    return None;
                }
                let river = &system.rivers[e];
                if river.history_grid.last() != case.grid.first() {
                    return None;
                }
                (river.history_release.last()? - rate.constant) / weight
            } else if self.isolated_forebay(g) {
                forebays.push((g, source));
                continue;
            } else {
                return None;
            };
            self.withdrawal_guess(source, q, &mut unit_flow[g]);
            for (v, &t) in columns[self.routing.columns.units[g].clone()]
                .iter_mut()
                .zip(&self.layout.unit_flow(g).interval)
            {
                *v = unit_flow[g][t];
            }
        }
        // Match each isolated forebay's held discharge to the actual routed
        // volume, including water emitted before the horizon.
        self.routing.complete_columns(&mut columns);
        for (g, r) in forebays {
            let mesh = self.layout.node(r);
            let rates: Vec<_> = self.routing.reservoir_net[r]
                .iter()
                .map(|rate| rate.value(&columns))
                .collect();
            unit_flow[g] = mesh.mean_row(&rates, 0.).ok()?;
            for (t, q) in unit_flow[g].iter_mut().enumerate() {
                *q += case.inflow(r, t);
            }
        }
        let controls = crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: system
                .units
                .iter()
                .map(|u| vec![u.operation.initial_on; nt])
                .collect(),
            unit_flow,
            river_opening: self
                .data
                .operating
                .river_gate
                .iter()
                .map(|row| row.iter().map(|b| b.min).collect())
                .collect(),
            tunnel_opening: self
                .data
                .operating
                .tunnels
                .iter()
                .map(|row| row.iter().map(|v| v.positions[0].opening).collect())
                .collect(),
        };
        let schedule = self.reconstruct_before(&controls, deadline).ok()?;
        if !schedule.validation.feasible {
            return None;
        }
        self.resolve_controls(schedule, &controls, &options.time_accuracy, deadline)
            .ok()
            .filter(|s| {
                s.validation.feasible && s.time_error.as_ref().is_some_and(|e| e.converged())
            })
    }

    /// Search a smooth drawdown direction. A unit mean increment has
    /// cumulative volume 3600 * elapsed² / duration at operating boundaries.
    fn drawdown(
        &self,
        base: &Schedule,
        options: &SolveOptions,
        deadline: Deadline,
    ) -> Option<Schedule> {
        let p = self
            .on_time_before(&base.time, base.transport_substeps, deadline)
            .ok()?;
        let case = self.case();
        let topo = &self.data.topology;
        let nt = case.prices.len();
        let duration = case.grid[nt] - case.grid[0];
        let shape: Vec<_> = case
            .grid
            .windows(2)
            .map(|w| ((w[0] - case.grid[0]) + (w[1] - case.grid[0])) / duration)
            .collect();
        let from = base.controls().ok()?;
        let mut changes = Vec::new();
        let mut forebays = Vec::new();
        for (g, unit) in case.system.units.iter().enumerate() {
            if unit.mode != crate::UnitMode::Generate || !from.commitment[g].iter().all(|&on| on) {
                continue;
            }
            let source = topo.unit_nodes[g].0;
            if topo.unit_outfalls[g].is_none() {
                if self.isolated_forebay(g) {
                    forebays.push((g, source));
                }
                continue;
            }
            let Some(r) = self.single_reservoir(source) else {
                continue;
            };
            let mut mean = (base.storage[r].last()?
                - p.data.operating.reservoirs[r].storage[nt].min)
                / (3600. * duration);
            for (t, &s) in shape.iter().enumerate() {
                mean = mean.min((p.data.operating.units[g][t].flow.max - from.unit_flow[g][t]) / s);
            }
            if mean > 0. {
                changes.push((g, mean));
            }
        }
        if changes.is_empty() {
            return None;
        }

        let mut controls = from.clone();
        let mut step = 1.;
        let original = p.routing.physical_columns(base);
        'trial: while step >= 1e-3 {
            deadline.check().ok()?;
            let mut columns = original[..p.routing.primary_columns].to_vec();
            for &(g, mean) in &changes {
                for (t, &s) in shape.iter().enumerate() {
                    controls.unit_flow[g][t] = from.unit_flow[g][t] + s * mean * step;
                }
                for (q, &t) in columns[p.routing.columns.units[g].clone()]
                    .iter_mut()
                    .zip(&p.layout.unit_flow(g).interval)
                {
                    *q = controls.unit_flow[g][t];
                }
            }
            // Eliminate the forebay balance in operating coordinates. Match
            // integrated arrival changes, leaving the original net storage
            // change intact for fixed lateral flows.
            p.routing.complete_columns(&mut columns);
            for &(g, r) in &forebays {
                let rates: Vec<_> = p.routing.reservoir_net[r]
                    .iter()
                    .map(|rate| rate.value(&columns) - rate.value(&original))
                    .collect();
                let delta = p.layout.node(r).mean_row(&rates, 0.).ok()?;
                // Limit the change in the added discharge to one forebay
                // volume per interval before investing in finer integration.
                let mut prior = 0.;
                for (t, d) in delta.into_iter().enumerate() {
                    let bounds = p.data.operating.reservoirs[r].interval_storage[t];
                    let seconds = 3600. * (case.grid[t + 1] - case.grid[t]);
                    if (d - prior).abs() * seconds > bounds.max - bounds.min {
                        step *= 0.5;
                        continue 'trial;
                    }
                    prior = d;
                    controls.unit_flow[g][t] = from.unit_flow[g][t] + d;
                }
            }
            // Reject a physical excursion before spending the trial budget
            // refining a fixed, inadmissible control trajectory.
            if let Ok(s) = p.reconstruct_before(&controls, deadline)
                && s.validation.feasible
                && s.objective > base.objective
                && let Ok(s) = p.integrate_controls(
                    s,
                    &controls,
                    &options.time_accuracy,
                    deadline,
                    super::refinement::ReplayMode::Backtrack,
                )
                && s.validation.feasible
                && s.objective > base.objective
                && s.time_error.as_ref().is_some_and(|e| e.converged())
            {
                return Some(s);
            }
            step *= 0.5;
        }
        None
    }

    pub(crate) fn solve_schedule(
        &self,
        options: &SolveOptions,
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
                        self.layout
                            .schedule_time(&self.data.topology)
                            .component_grids(),
                        self.routing.transport_substeps,
                        deadline,
                    )?
                    .1
                }
                Err(error) => return Err(error),
            }),
            (None, _) => None,
        };
        // Verification and projected improvements share one allowance.
        // Keep the second half for commitment and nonlinear dispatch.
        let initialization_deadline = Deadline::after(started, options.time_limit * 0.5);
        if let (Some(schedule), Some(controls)) = (reference.take(), initial) {
            reference = Some(self.resolve_controls(
                schedule,
                controls,
                &options.time_accuracy,
                initialization_deadline,
            )?);
        }
        let mut best = if reference.as_ref().is_some_and(|s| s.validation.feasible) {
            reference.take()
        } else if initial.is_none() {
            self.continue_releases(options, initialization_deadline)
        } else {
            None
        };
        if self.routing.has_dispersion
            && let Some(s) = &best
            && let Some(trial) = self.drawdown(s, options, initialization_deadline)
        {
            best = Some(trial);
        }
        // Coarse commitments only supply incumbents. Both partitions can
        // miss the same switch, even when their objectives agree exactly.
        // Share the initialization deadline so the second half remains
        // available to search over every original switching time.
        if initial.is_none()
            && best.is_none()
            && self.case().prices.len() >= aggregation::MIN_INTERVALS
            && !self.case().system.units.is_empty()
            && !self.routing.has_dispersion
            && self.case().commitment.is_empty()
            && self.case().reserve_groups.is_empty()
            && self.observations.domains.is_empty()
        {
            for grid in [Partition::Price, Partition::Regular] {
                let remaining = initialization_deadline.remaining();
                if remaining <= 0.01 {
                    break;
                }
                let proposal_deadline =
                    Deadline::after(Instant::now(), remaining.min(options.time_limit / 4.));
                let Ok(Some(seed)) = aggregation::proposal(self, grid, proposal_deadline) else {
                    continue;
                };
                let mut budget = options.clone();
                budget.time_limit = initialization_deadline
                    .remaining()
                    .min(options.time_limit / 4.);
                if budget.time_limit <= 0.01 {
                    break;
                }
                let Ok(trial) = self.dispatch(
                    seed.controls.clone(),
                    Some(&seed),
                    &budget,
                    initialization_deadline,
                    StartMode::Aggregated,
                ) else {
                    continue;
                };
                if !trial.validation.feasible
                    || !trial.time_error.as_ref().is_some_and(|e| e.converged())
                {
                    continue;
                }
                if best.as_ref().is_none_or(|s| trial.objective > s.objective) {
                    best = Some(trial);
                }
            }
        }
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
                proposals = match commitment::propose(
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
            }
            let physical_start = if dispatched.len() == 1 {
                best.as_ref()
                    .or(reference.as_ref())
                    .map(|s| Proposal::from_schedule(self, s))
                    .transpose()?
                    .filter(|p| p.controls == proposal.controls)
            } else {
                None
            };
            let result = match self.dispatch(
                proposal.controls.clone(),
                physical_start.as_ref().or(Some(&proposal)),
                &budget,
                deadline,
                StartMode::Original,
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
                .case()
                .system
                .units
                .iter()
                .enumerate()
                .map(|(g, u)| {
                    self.data.operating.units[g]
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
                .data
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
                        DiscreteControls {
                            unit_on,
                            gate_position,
                            river_on: vec![],
                        },
                        None,
                        &budget,
                        deadline,
                        StartMode::Original,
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
            let start = Proposal::from_schedule(self, &result)?;
            let mut budget = options.clone();
            budget.time_limit = remaining;
            let refined = match self.dispatch(
                start.controls.clone(),
                Some(&start),
                &budget,
                deadline,
                StartMode::Original,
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

impl PreparedProblem<'_> {
    fn dispatch(
        &self,
        controls: DiscreteControls,
        start: Option<&Proposal>,
        options: &SolveOptions,
        deadline: Deadline,
        mode: StartMode,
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
        let mut restored_seed = false;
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
                let revenue = if mode == StartMode::Original
                    && !feasible
                    && projected.is_some()
                    && budget.time_limit > 0.02
                {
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
                    restored_seed = mode == StartMode::Aggregated;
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
                // After lifting coarse flows, spend at most the cost of
                // feasibility recovery again on the first revenue step.
                if restored_seed {
                    budget.time_limit = budget.time_limit.min(started.elapsed().as_secs_f64());
                }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DelayCurve, RiverTransport, ScheduleCase};

    fn dispersed_cascade() -> ScheduleCase {
        let mut case: ScheduleCase =
            serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap();
        for river in &mut case.system.rivers {
            let RiverTransport::Fixed { delay } = river.transport else {
                unreachable!()
            };
            river.transport = RiverTransport::Distributed {
                curves: vec![DelayCurve::new(0., vec![0., 2. * delay], vec![1.]).unwrap()],
            };
        }
        case
    }

    #[test]
    fn dispersed_fortnight_respects_storage_and_finer_transport_replay() {
        let mut case = dispersed_cascade();
        case.grid = (0..=336).map(f64::from).collect();
        case.prices = vec![60.; 336];
        case.inflows.insert("Upper A".into(), vec![9.; 336]);
        case.inflows.insert("Upper B".into(), vec![6.; 336]);
        // Holding the old 5 m³/s outflow would add 1,209,600 m³ to B,
        // exceeding its remaining capacity of 1,000,000 m³.
        let problem = PreparedProblem::new(&case).unwrap();
        let options = SolveOptions::default();
        let schedule = problem
            .continue_releases(&options, Deadline::default())
            .unwrap();
        let (fine, error) = problem
            .validate_replay(&schedule, &options.time_accuracy)
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        let terminal = *fine.storage[1].last().unwrap();
        assert!((terminal - 3_604_800.).abs() < 1e-3);

        let improved = problem
            .drawdown(&schedule, &options, Deadline::default())
            .unwrap();
        let (fine, error) = problem
            .validate_replay(&improved, &options.time_accuracy)
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        assert!(fine.objective > schedule.objective);
        assert_eq!(
            schedule.controls().unwrap().commitment,
            improved.controls().unwrap().commitment
        );
        assert!(
            problem
                .drawdown(&schedule, &options, Deadline::after(Instant::now(), 0.))
                .is_none()
        );
    }

    #[test]
    fn steady_outfall_history_balances_the_forebay_and_respects_commitment() {
        let mut case = dispersed_cascade();
        let options = SolveOptions::default();
        let problem = PreparedProblem::new(&case).unwrap();
        let schedule = problem
            .continue_releases(&options, Deadline::default())
            .unwrap();
        assert!(schedule.validation.feasible);
        assert!(schedule.time_error.unwrap().converged());
        for (flow, expected) in schedule.unit_flow.iter().zip([10., 5., 15.]) {
            assert!(flow.iter().all(|q| (q - expected).abs() < 1e-8));
        }
        case.commitment
            .insert("A".into(), vec![false; case.prices.len()]);
        let problem = PreparedProblem::new(&case).unwrap();
        assert!(
            problem
                .continue_releases(&options, Deadline::default())
                .is_none()
        );
    }
}
