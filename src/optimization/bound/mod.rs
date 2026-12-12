//! Objective bounds from linear envelopes and coupled spatial search.
//! Both models conserve water using the declared hydraulic grid and transport quadrature.

mod curves;
mod hydraulics;
mod relaxation;

use crate::{
    Bounds, Controls, Error, PreparedProblem, Schedule, SolveOptions,
    operation::equations::{OperatingExpressions, constrain},
    optimization::nlp::linear_expression,
};
use oximo::{ScipOptions, prelude::*, solvers::Scip};
use serde::{Deserialize, Serialize};
use std::time::{Duration, Instant};

/// Scope of the objective bound. Case-level prescriptions apply in either scope.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundScope {
    #[default]
    Case,
    ScheduleUnitCommitment,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ObjectiveBound {
    pub scope: BoundScope,
    pub hydraulic_grid: Vec<f64>,
    pub transport_substeps: usize,
    pub feasible_value: f64,
    /// Numerical SCIP bound for the stated interval model.
    pub upper_bound: f64,
    /// Bound from the coupled nonlinear model, when the solver returned one.
    #[serde(default)]
    pub coupled_upper_bound: Option<f64>,
    pub absolute_gap: f64,
    /// Absolute gap divided by max(1, |feasible_value|).
    pub relative_gap: f64,
}

/// A verified dispatch and an enclosing numerical bound at the same resolution.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BoundedSchedule {
    pub schedule: Schedule,
    pub bound: ObjectiveBound,
}

struct Relaxation {
    upper_bound: f64,
    controls: Option<Controls>,
    coupled_upper_bound: Option<f64>,
}

impl ObjectiveBound {
    fn new(schedule: &Schedule, scope: BoundScope, relaxation: &Relaxation) -> Result<Self, Error> {
        let upper_bound = relaxation.upper_bound;
        let feasible_value = schedule.objective;
        if upper_bound < feasible_value {
            return Err(Error::Solver(format!(
                "the numerical upper bound {upper_bound} is below the reconstructed objective {feasible_value}"
            )));
        }
        let absolute_gap = upper_bound - feasible_value;
        Ok(Self {
            scope,
            hydraulic_grid: schedule.grid.clone(),
            transport_substeps: schedule.transport_substeps,
            feasible_value,
            upper_bound,
            coupled_upper_bound: relaxation.coupled_upper_bound,
            absolute_gap,
            relative_gap: absolute_gap / feasible_value.abs().max(1.),
        })
    }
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
        let controls = feasible.controls()?;
        let fixed =
            (scope == BoundScope::ScheduleUnitCommitment).then_some(controls.commitment.as_slice());
        let relaxation =
            problem.solve_relaxation(fixed, allowance, Some(feasible.objective), 0., None)?;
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
        let controls = best.controls()?;
        let fixed =
            (scope == BoundScope::ScheduleUnitCommitment).then_some(controls.commitment.as_slice());
        let remaining = options.time_limit - started.elapsed().as_secs_f64();
        if remaining <= 0.01 {
            return Err(Error::Solver(
                "time allowance expired before solving the objective bound".into(),
            ));
        }
        let mut relaxation = problem.solve_relaxation(
            fixed,
            Duration::from_secs_f64(remaining / 2.),
            Some(best.objective),
            0.,
            Some(controls.clone()),
        )?;
        let mut budget = options.clone();
        budget.time_limit -= started.elapsed().as_secs_f64();
        if let Some(controls) = relaxation.controls.take()
            && budget.time_limit > 0.01
            && let Ok(trial) = problem.refine(&controls, &budget)
            && trial.validation.feasible
            && let Ok(controls) = trial.controls()
            && let Ok(mut physical) = problem.reconstruct(&controls)
            && physical.validation.feasible
            && physical.objective > best.objective
            && let Ok((fine, error)) = problem.validate_replay(&physical, &options.time_accuracy)
            && fine.validation.feasible
            && error.converged()
        {
            physical.solver_status = trial.solver_status;
            physical.iterations = trial.iterations;
            physical.time_error = Some(error);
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
    ) -> Result<BoundedSchedule, Error> {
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
            (problem, Some(schedule))
        } else {
            (
                self.on_mesh(&self.mesh.grid, self.routing.transport_substeps)?,
                None,
            )
        };
        let case = problem.case();
        let nt = case.prices.len();
        let controls = match &incumbent {
            Some(s) => s.controls()?,
            None => Controls {
                head_guess: None,
                reserve_capacity: None,
                commitment: vec![vec![false; nt]; case.system.units.len()],
                unit_flow: vec![vec![0.; nt]; case.system.units.len()],
                river_opening: problem
                    .data
                    .operating
                    .river_gate
                    .iter()
                    .map(|row| row.iter().map(|b| b.min).collect())
                    .collect(),
                tunnel_opening: problem
                    .data
                    .operating
                    .tunnels
                    .iter()
                    .map(|row| row.iter().map(|cell| cell.positions[0].opening).collect())
                    .collect(),
            },
        };
        let clock = Instant::now();
        let mut relaxation = problem.solve_relaxation(
            None,
            allowance,
            incumbent.as_ref().map(|s| s.objective),
            max_relative_gap,
            Some(controls),
        )?;
        // Only the objective of a reconstructed and independently replayed
        // trajectory may be compared with this grid's global upper bound.
        let verify = |controls: &Controls| -> Option<Schedule> {
            let mut trial = problem.reconstruct(controls).ok()?;
            if !trial.validation.feasible {
                return None;
            }
            let (fine, error) = problem.validate_replay(&trial, accuracy).ok()?;
            if !fine.validation.feasible || !error.converged() {
                return None;
            }
            trial.time_error = Some(error);
            Some(trial)
        };
        let remaining = || allowance.saturating_sub(clock.elapsed());
        // Use the same projection for an integral master point and for
        // an adaptive dispatch whose active limits shifted on this grid.
        // Projection is local. Only replay can accept the resulting flows.
        let recover = |controls: &Controls| {
            verify(controls).or_else(|| {
                let time_limit = remaining().as_secs_f64();
                if saved.is_some() || time_limit <= 0.01 {
                    return None;
                }
                let budget = SolveOptions {
                    time_limit,
                    ..options.clone()
                };
                let projected = problem.project_flows(controls, &budget).ok()?;
                verify(&projected.controls().ok()?)
            })
        };
        let meets_target = |s: &Schedule| {
            relaxation.upper_bound - s.objective <= max_relative_gap * s.objective.abs().max(1.)
        };
        if let Some(controls) = relaxation.controls.take() {
            if let Some(trial) = recover(&controls)
                && incumbent
                    .as_ref()
                    .is_none_or(|s| trial.objective > s.objective)
            {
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
                    );
                }
            }
        }
        let schedule = incumbent.ok_or_else(|| {
            Error::Solver(format!(
                "no verified incumbent for case upper bound {}",
                relaxation.upper_bound
            ))
        })?;
        // An integral master can still overestimate generation. With a
        // verified lower bound, resume bounding with the spatial model.
        if saved.is_none()
            && !meets_target(&schedule)
            && remaining().as_secs_f64() > 0.01
            && relaxation.coupled_upper_bound.is_none()
        {
            let tighter = problem.solve_relaxation(
                None,
                remaining(),
                Some(schedule.objective),
                max_relative_gap,
                None,
            )?;
            if tighter.upper_bound < relaxation.upper_bound {
                relaxation = tighter;
            }
        }
        let bound = ObjectiveBound::new(&schedule, BoundScope::Case, &relaxation)?;
        Ok(BoundedSchedule { schedule, bound })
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

    fn solve_relaxation(
        &self,
        fixed_unit_commitment: Option<&[Vec<bool>]>,
        allowance: Duration,
        feasible: Option<f64>,
        max_relative_gap: f64,
        controls: Option<Controls>,
    ) -> Result<Relaxation, Error> {
        let started = Instant::now();
        let (case, mesh, topology, routing, operating) = (
            self.case(),
            &self.mesh,
            &self.data.topology,
            &self.routing,
            &self.data.operating,
        );
        let system = &case.system;
        let nr = system.reservoirs.len();
        let nu = system.units.len();
        let nc = case.prices.len();
        let nt = mesh.dt.len();
        let model = Model::new("hydropower objective bound");
        variable!(model, 0. <= storage[r in 0..nr,t in 0..=nt] <= 1.);
        variable!(model, q[g in 0..nu,t in 0..nt] >= 0.);
        variable!(model, power[g in 0..nu,t in 0..nt] >= 0.);
        variable!(model, tunnel[e in 0..system.tunnels.len(),t in 0..nt]);
        variable!(model, withdrawal[e in 0..routing.outlets.len(),t in 0..nt]);
        variable!(model, transfer[k in 0..routing.transfers.len()] >= 0.);
        variable!(model, on[g in 0..nu,j in 0..nc], Bin);
        variable!(model, 0. <= start[g in 0..nu,j in 0..nc] <= 1.);
        variable!(model, 0. <= plant_on[p in 0..system.plants.len(),j in 0..nc] <= 1.);
        let zero: Expr<'_> = Expr::constant(storage[[0, 0]].arena(), 0.).into();
        let flow_scale = system
            .units
            .iter()
            .map(|u| u.flow.max)
            .chain(system.tunnels.iter().map(|e| e.capacity))
            .chain(system.rivers.iter().map(|r| r.capacity))
            .fold(1., f64::max);
        let mut value = zero;
        let mut columns = Vec::new();
        let mut column_bounds = Vec::new();
        let mut all_power = Vec::new();
        let mut all_flow = Vec::new();
        let mut all_on = Vec::new();
        let mut all_start = Vec::new();
        let mut all_stop = Vec::new();
        for (g, unit) in system.units.iter().enumerate() {
            let power_scale = unit.power.max.max(1.);
            let mut starts = Vec::new();
            let mut stops = Vec::new();
            for j in 0..nc {
                let state = on[[g, j]];
                let previous = if j == 0 {
                    zero + f64::from(unit.operation.initial_on)
                } else {
                    on[[g, j - 1]].into()
                };
                let started = start[[g, j]];
                constraint!(model, started >= state - previous);
                constraint!(model, started <= state);
                constraint!(model, started <= 1. - previous);
                let stopped = started - state + previous;
                let limits = &operating.units[g][j];
                let fixed = fixed_unit_commitment
                    .map(|u| u[g][j])
                    .or_else(|| case.commitment.get(&unit.name).map(|u| u[j]));
                if let Some(fixed) = fixed {
                    model.fix(state, f64::from(fixed))?;
                }
                value = value - started * limits.startup_cost - stopped * limits.shutdown_cost;
                starts.push(started.into());
                stops.push(stopped);
            }
            let mut unit_power = Vec::new();
            let mut unit_flow = Vec::new();
            for t in 0..nt {
                let j = mesh.interval[t];
                let limits = &operating.units[g][j];
                let state = on[[g, j]];
                let flow = q[[g, t]];
                let first = mesh.cells[j].start;
                if unit.pump_characteristic.is_none() && t != first {
                    constraint!(model, flow == q[[g, first]]);
                }
                let p = power[[g, t]];
                let head = self.unit_head_bounds(g, j);
                let discharge = if let crate::Efficiency::Table(table) = &unit.efficiency {
                    let table = table.discharge_bounds(head);
                    Bounds::new(
                        limits.flow.min.max(table.min),
                        limits.flow.max.min(table.max),
                    )
                } else {
                    limits.flow
                };
                constraint!(model, flow >= state * (discharge.min / flow_scale));
                constraint!(model, flow <= state * (discharge.max / flow_scale));
                constraint!(model, p >= state * (limits.power.min / power_scale));
                constraint!(model, p <= state * (limits.power.max / power_scale));
                columns.push((flow * flow_scale).into());
                column_bounds.push(Bounds::new(0., discharge.max.max(0.)));
                unit_flow.push((flow * flow_scale).into());
                unit_power.push((p * power_scale).into());
                value = value
                    + p * (power_scale * unit.mode.power_sign() * case.prices[j] * mesh.dt[t]);
            }
            all_power.push(unit_power);
            all_flow.push(unit_flow);
            all_on.push((0..nc).map(|j| on[[g, j]].into()).collect());
            all_start.push(starts);
            all_stop.push(stops);
        }
        let plant_states: Vec<Vec<Expr<'_>>> = topology
            .plant_units
            .iter()
            .enumerate()
            .map(|(p, units)| {
                (0..nc)
                    .map(|j| {
                        let state = plant_on[[p, j]];
                        let mut total = zero;
                        for &g in units {
                            constraint!(model, on[[g, j]] <= state);
                            total = total + on[[g, j]];
                        }
                        constraint!(model, state <= total);
                        state.into()
                    })
                    .collect()
            })
            .collect();
        let reserve = if self.data.reserves.groups.is_empty() {
            None
        } else {
            let reserve = crate::reserves::allocate(self, &model, &all_on, None, zero)?;
            crate::reserves::constrain_power(
                self,
                &model,
                &reserve,
                &all_on,
                &plant_states,
                &all_power,
                zero,
            );
            value = value + reserve.value;
            Some(reserve)
        };
        constrain(
            &model,
            case,
            topology,
            operating,
            &OperatingExpressions {
                power: mesh.means(&all_power, zero)?,
                flow: mesh.means(&all_flow, zero)?,
                on: all_on.clone(),
                starts: all_start.clone(),
                stops: all_stop,
                plant_on: plant_states.clone(),
            },
        );

        for (e, intervals) in operating.tunnels.iter().enumerate() {
            let (a, b) = topology.tunnel_nodes[e];
            for t in 0..nt {
                let j = mesh.interval[t];
                let interval = &intervals[j];
                let capacity = Bounds::new(
                    if topology.tunnel_outfalls[e].is_some() {
                        0.
                    } else {
                        -interval.capacity
                    },
                    interval.capacity,
                );
                let source = self.node_head_bounds(a, j);
                let target = self.node_head_bounds(b, j);
                let bounds = interval
                    .positions
                    .iter()
                    .map(|gate| {
                        if gate.opening == 0. {
                            Bounds::new(0., 0.)
                        } else {
                            crate::hydraulics::physics::tunnel_discharge_bounds(
                                source,
                                target,
                                gate.resistance,
                                capacity,
                            )
                        }
                    })
                    .fold(Bounds::new(f64::INFINITY, f64::NEG_INFINITY), |a, b| {
                        Bounds::new(a.min.min(b.min), a.max.max(b.max))
                    });
                model.set_bounds(
                    tunnel[[e, t]],
                    bounds.min / flow_scale,
                    bounds.max / flow_scale,
                )?;
                columns.push((tunnel[[e, t]] * flow_scale).into());
                column_bounds.push(bounds);
            }
        }
        for (e, &r) in routing.outlets.iter().enumerate() {
            let law = &system.rivers[r].law;
            for (t, &j) in mesh.interval.iter().enumerate() {
                let capacity = operating.river_capacity[r][j];
                let bounds = if matches!(law, crate::RiverLaw::Controlled) {
                    // Only the controllable portion is withdrawn from storage.
                    let net = capacity - operating.river_inflow[r][j];
                    let gate = operating.river_gate[r][j];
                    // A single gate command is held across hydraulic steps.
                    let first = mesh.cells[j].start;
                    if t != first {
                        constraint!(model, withdrawal[[e, t]] == withdrawal[[e, first]]);
                    }
                    Bounds::new(net * gate.min, net * gate.max)
                } else {
                    Bounds::new(if law.is_delta() { -capacity } else { 0. }, capacity)
                };
                model.set_bounds(
                    withdrawal[[e, t]],
                    bounds.min / flow_scale,
                    bounds.max / flow_scale,
                )?;
                columns.push((withdrawal[[e, t]] * flow_scale).into());
                column_bounds.push(bounds);
            }
        }
        // Every represented fraction is nonnegative and their sum is at most
        // the release. The remaining fraction is eliminated by conservation.
        let mut partition = zero;
        for (k, equation) in routing.transfers.iter().enumerate() {
            let fraction = transfer[[k]];
            match equation {
                crate::river::TransferEquation::Linear { flow } => {
                    let reachable = flow.bounds(&column_bounds);
                    let range = Bounds::new(reachable.min.max(0.), reachable.max.max(0.));
                    model.set_bounds(fraction, range.min / flow_scale, range.max / flow_scale)?;
                    let release = linear_expression(flow, &columns, zero);
                    constraint!(model, fraction == release / flow_scale);
                    columns.push((fraction * flow_scale).into());
                    column_bounds.push(range);
                }
                crate::river::TransferEquation::Fraction {
                    flow,
                    fraction: law,
                    partition_end,
                } => {
                    let reference = Bounds::new(law.references[0], *law.references.last().unwrap());
                    // An upstream transfer already has a flow enclosure when it enters
                    // the next partition. Bound the local quadratic flux on that range.
                    let reachable = flow.bounds(&column_bounds);
                    let domain = Bounds::new(
                        reachable.min.max(reference.min),
                        reachable.max.min(reference.max),
                    );
                    let domain = if domain.min <= domain.max {
                        domain
                    } else {
                        reference
                    };
                    // Match the residual allowance in the scaled nonlinear transport law.
                    let pad = 1e-9 * reference.max.max(1.);
                    let range = law.affine_residual_bounds_on(0., domain);
                    let range = Bounds::new((range.min - pad).max(0.), range.max + pad);
                    model.set_bounds(fraction, range.min / flow_scale, range.max / flow_scale)?;
                    let release = linear_expression(flow, &columns, zero);
                    if domain.max > domain.min {
                        let slope = (law.data(domain.max).value - law.data(domain.min).value)
                            / (domain.max - domain.min);
                        let slopes = [
                            slope,
                            law.data(domain.min).gradient[0],
                            law.data(domain.max).gradient[0],
                        ];
                        for (i, &slope) in slopes.iter().enumerate() {
                            if slopes[..i].contains(&slope) {
                                continue;
                            }
                            let residual = fraction - release * (slope / flow_scale);
                            let error = law.affine_residual_bounds_on(slope, domain);
                            constraint!(model, (error.min - pad) / flow_scale <= residual <= (error.max + pad) / flow_scale);
                        }
                    }
                    partition = partition + fraction;
                    if *partition_end {
                        constraint!(model, partition <= release / flow_scale);
                        partition = zero;
                    }
                    columns.push((fraction * flow_scale).into());
                    column_bounds.push(range);
                }
            }
        }

        let storage_domains = relaxation::StorageDomains::new(self, &column_bounds)?;
        for (r, reservoir) in system.reservoirs.iter().enumerate() {
            let base = reservoir.storage.min;
            let range = reservoir.storage.max - base;
            for (t, bounds) in storage_domains.vertex[r].iter().enumerate() {
                model.set_bounds(
                    storage[[r, t]],
                    (bounds.min - base) / range,
                    (bounds.max - base) / range,
                )?;
            }
            model.fix(storage[[r, 0]], (reservoir.initial_storage - base) / range)?;
            for (j, vertices) in mesh.vertices.windows(2).enumerate() {
                let change = storage[[r, vertices[1]]] - storage[[r, vertices[0]]];
                let limit = operating.reservoirs[r].volume_change[j];
                if let Some(up) = limit.up {
                    constraint!(model, change <= up / range);
                }
                if let Some(down) = limit.down {
                    constraint!(model, -change <= down / range);
                }
            }
        }
        for node in 0..nr + system.junctions.len() {
            for t in 0..nt {
                let mut net = zero;
                for &(g, sign) in &topology.incidence[node] {
                    net = net + q[[g, t]] * sign;
                }
                for &(e, sign) in &topology.tunnel_incidence[node] {
                    net = net + tunnel[[e, t]] * sign;
                }
                if node < nr {
                    let range =
                        system.reservoirs[node].storage.max - system.reservoirs[node].storage.min;
                    let inflow = operating.reservoirs[node].inflow[mesh.interval[t]];
                    let river = linear_expression(&routing.reservoir_net[node][t], &columns, zero);
                    let change = (storage[[node, t + 1]] - storage[[node, t]])
                        * (range / (3600. * mesh.dt[t]) / flow_scale);
                    constraint!(model, change == net + (river + inflow) / flow_scale);
                    let volume = &system.reservoirs[node].storage;
                    let bounds = operating.reservoirs[node].interval_storage[mesh.interval[t]];
                    for (fraction, correction) in &routing.storage_shape[node][t] {
                        if *fraction > 0. && *fraction < 1. {
                            let state = storage[[node, t]] * (1. - fraction)
                                + storage[[node, t + 1]] * *fraction
                                + linear_expression(correction, &columns, zero) / range;
                            constraint!(model, state >= (bounds.min - volume.min) / range);
                            constraint!(model, state <= (bounds.max - volume.min) / range);
                        }
                    }
                } else {
                    constraint!(model, net == 0.);
                }
            }
        }
        for (r, release) in routing.releases.iter().enumerate() {
            let signed = system.rivers[r].law.is_delta();
            for (t, rate) in release.rates.iter().enumerate() {
                let interval = case
                    .grid
                    .partition_point(|&t0| t0 <= release.grid[t])
                    .saturating_sub(1)
                    .min(nc - 1);
                let limit = operating.river_capacity[r][interval] / flow_scale;
                let rate = linear_expression(rate, &columns, zero) / flow_scale;
                constraint!(model, rate <= limit);
                if signed {
                    constraint!(model, rate >= -limit);
                }
            }
        }
        self.observations.constrain(&model, &columns, zero);
        value = value + linear_expression(&self.water_value, &columns, zero);
        value = value - self.observations.cost(&model, &columns, zero, None)?;
        let storage_rows: Vec<Vec<Expr<'_>>> = (0..nr)
            .map(|r| (0..=nt).map(|t| storage[[r, t]].into()).collect())
            .collect();
        let tunnel_rows: Vec<Vec<Expr<'_>>> = (0..system.tunnels.len())
            .map(|e| {
                (0..nt)
                    .map(|t| (tunnel[[e, t]] * flow_scale).into())
                    .collect()
            })
            .collect();
        let withdrawal_rows: Vec<Vec<Expr<'_>>> = (0..routing.outlets.len())
            .map(|r| {
                (0..nt)
                    .map(|t| (withdrawal[[r, t]] * flow_scale).into())
                    .collect()
            })
            .collect();
        let network = hydraulics::Network {
            storage: &storage_rows,
            storage_domain: &storage_domains.cell,
            flow: &all_flow,
            power: &all_power,
            unit_on: &all_on,
            starts: &all_start,
            plant_on: &plant_states,
            reserve: reserve.as_ref(),
            tunnel: &tunnel_rows,
            withdrawal: &withdrawal_rows,
            columns: &columns,
            zero,
        };
        let domains = network.reachable_heads(self)?;
        let mut conversion = vec![vec![None; nt]; nu];
        for (g, unit) in system.units.iter().enumerate() {
            let (a, b) = topology.unit_nodes[g];
            let power_scale = unit.power.max.max(1.);
            for (t, &j) in mesh.interval.iter().enumerate() {
                let limits = &operating.units[g][j];
                let head = self.unit_head_from_nodes(g, j, domains[t][a], domains[t][b]);
                let flow = q[[g, t]];
                let p = power[[g, t]];
                let mut per_discharge =
                    crate::hydraulics::machine::power_per_discharge_bounds(unit, limits.flow, head);
                if let crate::Efficiency::Table(table) = &unit.efficiency
                    && unit.mode == crate::UnitMode::Generate
                {
                    let efficiency = table.efficiency_bounds(limits.flow, head);
                    let best = efficiency.max.clamp(unit.minimum_efficiency, 1.);
                    let max_electrical = unit
                        .generator_efficiency_curve
                        .as_ref()
                        .map_or(1., |c| c.values().iter().copied().fold(0., f64::max));
                    let line = curves::conversion(table, limits.flow, head, max_electrical);
                    per_discharge.max = (per_discharge.max * best).min(line.peak);
                    conversion[g][t] = Some(line);
                    let electrical = unit
                        .generator_efficiency_curve
                        .as_ref()
                        .map_or(1., |curve| {
                            curve.values().iter().copied().fold(1., f64::min)
                        });
                    per_discharge.min = (0.00981
                        * head.min.max(0.)
                        * efficiency.min.clamp(unit.minimum_efficiency, best)
                        * electrical)
                        .max(per_discharge.min);
                }
                constraint!(
                    model,
                    p >= flow * (per_discharge.min * flow_scale / power_scale)
                );
                if per_discharge.max.is_finite() {
                    constraint!(
                        model,
                        p <= flow * (per_discharge.max * flow_scale / power_scale)
                    );
                }
            }
        }
        // With fixed tunnel positions, controlled withdrawals determine
        // the remaining gate decisions by inversion of their linear law.
        let direct = operating
            .tunnels
            .iter()
            .flatten()
            .all(|t| t.positions.len() == 1)
            && routing.outlets.iter().all(|&r| {
                matches!(system.rivers[r].law, crate::RiverLaw::Controlled)
                    || operating.river_gate[r].iter().all(|b| b.min == b.max)
            });
        let cold_master = direct && feasible.is_none();
        network.intake_power(self, &model, &domains, &conversion, cold_master);
        let target_levels = network.constrain_target_levels(self, &model, &storage_domains)?;
        value = value - network.constrain_economics(self, &model, &target_levels)?;
        // Gate-movement costs are nonnegative and enter with the exact gate graph.
        objective!(model, Max, value / 1000.);
        let mut solver = Scip::new();
        let mut solve = |time_limit| {
            let options = ScipOptions::default()
                .time_limit(time_limit)
                .threads(1)
                .int_param("lp/scaling", 2)
                .heuristics(oximo::ScipSetting::Off)
                .verbose(false);
            // Depth-first branch and bound reaches integral assignments
            // without a rounding heuristic. The MIP gap only terminates
            // this stage. Physical acceptance uses the external gap.
            let options = if cold_master {
                options
                    .real_param("limits/gap", max_relative_gap.min(1.))
                    .int_param("nodeselection/dfs/stdpriority", 10_000_000)
                    .int_param("branching/mostinf/priority", 10_000_000)
                    .separating(oximo::ScipSetting::Off)
            } else {
                options
            };
            // SCIP's relative MIP gap uses its own primal solution. Here
            // the verified objective already provides a lower bound. Stop
            // when the dual bound alone meets the requested tolerance.
            let options = if let Some(value) = feasible
                && max_relative_gap > 0.
            {
                let target = value + max_relative_gap * value.abs().max(1.);
                let limit = (target - 1e-8 * target.abs().max(1.)) / 1000.;
                if limit.is_finite() {
                    options.real_param("limits/dual", limit)
                } else {
                    options
                }
            } else {
                options
            };
            solver
                .solve(&model, &options)
                .map_err(|error| Error::Solver(error.to_string()))
        };
        let bound_of = |value: Option<f64>| {
            value
                .map(|b| b * 1000.)
                .filter(|b| b.is_finite())
                .map(|b| b + 1e-8 * b.abs().max(1.))
        };
        // Solve the water balance and power envelopes before allocating
        // the pressure variables and spatial nonlinear constraints. A
        // timeout here still yields a case bound if SCIP has a dual bound.
        let coarse = solve(allowance)?;
        let mut upper_bound = bound_of(coarse.best_bound);
        let mut coupled_upper_bound = None;
        let mut result = coarse;
        let mut coupled_controls = None;
        if !(cold_master && result.has_solution())
            && allowance.saturating_sub(started.elapsed()).as_secs_f64() > 0.01
            && upper_bound.is_none_or(|b| {
                feasible.is_none_or(|v| (b - v) / v.abs().max(1.) > max_relative_gap)
            })
        {
            let pressure = network.constrain_envelopes(self, &model, &domains)?;
            let coupled_model = network.constrain(self, &model, &pressure, &target_levels)?;
            objective!(model, Max, (value - coupled_model.cost) / 1000.);
            let remaining = allowance.saturating_sub(started.elapsed());
            if remaining.as_secs_f64() > 0.01 {
                let coupled = solve(remaining)?;
                coupled_upper_bound =
                    bound_of(coupled.best_bound).filter(|&b| feasible.is_none_or(|v| b >= v));
                if let Some(b) = coupled_upper_bound {
                    upper_bound = Some(upper_bound.map_or(b, |old| old.min(b)));
                }
                if coupled.has_solution()
                    && coupled
                        .objective()
                        .is_some_and(|x| feasible.is_none_or(|v| x * 1000. > v))
                {
                    result = coupled;
                    coupled_controls = Some((coupled_model, pressure));
                }
            }
        }
        let upper_bound = upper_bound
            .ok_or_else(|| Error::Solver("SCIP returned no finite objective bound".into()))?;
        let gates_defined = feasible.is_some() || coupled_controls.is_some() || direct;
        let controls = if gates_defined
            && let Some(mut controls) = controls
            && let Some(best) = result.best()
        {
            for g in 0..system.units.len() {
                for j in 0..nc {
                    let state = best.value(on[[g, j]].var_id().unwrap()).unwrap_or(0.) > 0.5;
                    controls.commitment[g][j] = state;
                    controls.unit_flow[g][j] = if state {
                        let limits = operating.units[g][j].flow;
                        let duration = mesh.duration[j];
                        mesh.cells[j]
                            .clone()
                            .map(|t| {
                                best.value(q[[g, t]].var_id().unwrap()).unwrap_or(0.)
                                    * flow_scale
                                    * (mesh.dt[t] / duration)
                            })
                            .sum::<f64>()
                            .clamp(limits.min, limits.max)
                    } else {
                        0.
                    };
                }
            }
            if coupled_controls.is_none() {
                for (k, &r) in routing.outlets.iter().enumerate() {
                    if !matches!(system.rivers[r].law, crate::RiverLaw::Controlled) {
                        continue;
                    }
                    for j in 0..nc {
                        let net = operating.river_capacity[r][j] - operating.river_inflow[r][j];
                        if net > 0. {
                            let gate = operating.river_gate[r][j];
                            let t = mesh.cells[j].start;
                            let q = best
                                .value(withdrawal[[k, t]].var_id().unwrap())
                                .ok_or_else(|| {
                                    Error::Solver("missing controlled withdrawal".into())
                                })?;
                            controls.river_opening[r][j] =
                                (q * flow_scale / net).clamp(gate.min, gate.max);
                        }
                    }
                }
            }
            if let Some((coupled, pressure)) = coupled_controls {
                let head = pressure
                    .node
                    .iter()
                    .map(|row| {
                        row.iter()
                            .map(|&h| result.value_of(h).ok().flatten())
                            .collect()
                    })
                    .collect::<Option<Vec<Vec<_>>>>();
                if let Some(head) = head {
                    controls.head_guess = Some(crate::HeadGuess {
                        grid: mesh.grid.clone(),
                        head,
                    });
                }

                for (e, row) in coupled.tunnel_opening.iter().enumerate() {
                    for (j, &expr) in row.iter().enumerate() {
                        if let Some(value) = result.value_of(expr).ok().flatten() {
                            controls.tunnel_opening[e][j] = operating.tunnels[e][j]
                                .positions
                                .iter()
                                .map(|gate| gate.opening)
                                .min_by(|a, b| (a - value).abs().total_cmp(&(b - value).abs()))
                                .unwrap();
                        }
                    }
                }
                for (k, row) in coupled.outlet_opening.iter().enumerate() {
                    let river = routing.outlets[k];
                    for (j, &expr) in row.iter().enumerate() {
                        if let Some(value) = result.value_of(expr).ok().flatten() {
                            let bounds = operating.river_gate[river][j];
                            controls.river_opening[river][j] = value.clamp(bounds.min, bounds.max);
                        }
                    }
                }
            }
            controls.reserve_capacity = reserve.map(|reserve| {
                crate::reserves::read_capacity(&reserve.ids(), |id| {
                    best.value(id).unwrap_or(f64::NAN)
                })
            });
            Some(controls)
        } else {
            None
        };
        Ok(Relaxation {
            upper_bound,
            controls,
            coupled_upper_bound,
        })
    }
}
