//! Variables and equations of the common-grid mixed-integer master.
//!
//! Indices: units `g`, plants `p`, reservoirs `r`, tunnels `e`, outlets `k`,
//! transfers `f`, hydraulic steps `t` inside operating intervals `j = j(t)`.
//! Every row is a relaxation of the physical model on the hydraulic grid, so
//! the optimum bounds the objective of any verified schedule from above.
//!
//! ```text
//! Variables (stored scaled; q̄ = flow_scale, P̄_g = max(P_g, 1))
//!   V[r,t] ∈ [0,1]    storage fraction at hydraulic vertices      t = 0..=T
//!   q[g,t] ≥ 0        unit discharge / q̄, held over j except fixed-speed pumps
//!   P[g,t] ≥ 0        electrical power / P̄_g
//!   Q[e,t]            tunnel flow / q̄, within the hull of gate-position ranges
//!   R[k,t]            outlet withdrawal / q̄, held over j for controlled gates
//!   F[f] ≥ 0          routed transfer / q̄
//!   z[g,j] ∈ {0,1},   y[g,j] ∈ [0,1] start,   u[p,j] ∈ [0,1] plant on
//!
//! maximize  Σ price P Δt − startup and shutdown costs + water value
//!           − observation costs − network costs
//! subject to
//!   startup, capacity  as in `optimization::commitment`
//!   plant on           z_g ≤ u_p ≤ Σ_g z_g
//!   transfer           F within secant and end tangents of each delay
//!                      fraction on its reachable flow range
//!   water balance      ΔV_r (V[r,t+1] − V[r,t]) / (3600 Δt) = incident flows
//!                      + arrivals + inflow;  junction flows sum to zero
//!   storage swing      arrival deviations conditional on running units
//!   storage path       V_min ≤ interior transport-knot storage ≤ V_max
//!   release            routed release ≤ river capacity, where not implied
//!   conversion         a q ≤ P ≤ b q over the reachable head range
//! ```
//!
//! `hydraulics` adds intake and reservoir power envelopes, priced target
//! levels and, for spatial branch and bound, the coupled pressure equations.
//! Columns follow routing order: unit flows, tunnels, withdrawals, transfers.
//! Each is stored in scaled form in SCIP and in m³/s in routing expressions.

use super::{Search, curves, hydraulics, relaxation};
use crate::{
    Bounds, Controls, Error, PreparedProblem,
    operation::equations::{OperatingExpressions, constrain},
    optimization::{commitment, nlp::linear_expression},
    reserves::ReserveVariables,
};
use oximo::prelude::*;

type Matrix<'m> = IndexedVar<'m, (usize, usize)>;

pub(super) struct Master<'m> {
    pub storage: Matrix<'m>,
    pub tunnel: Matrix<'m>,
    pub withdrawal: Matrix<'m>,
    flow: Matrix<'m>,
    power: Matrix<'m>,
    transfer: IndexedVar<'m, usize>,
    on: Matrix<'m>,
    start: Matrix<'m>,
    plant_on: Matrix<'m>,
    pub zero: Expr<'m>,
    pub flow_scale: f64,
    pub columns: Vec<Expr<'m>>,
    column_bounds: Vec<Bounds>,
}

/// Continuous quantities use hydraulic steps. Commitment and operating
/// expressions are indexed by the input schedule's operating intervals.
pub(super) struct Generation<'m> {
    pub implied_upper: Vec<(usize, f64)>,
    pub value: Expr<'m>,
    pub power: Vec<Vec<Expr<'m>>>,
    pub flow: Vec<Vec<Expr<'m>>>,
    pub operating: OperatingExpressions<'m>,
    pub reserve: Option<ReserveVariables<'m>>,
}

impl<'m> Master<'m> {
    pub fn new(problem: &PreparedProblem<'_>, model: &'m Model) -> Self {
        let system = &problem.case().system;
        let routing = &problem.routing;
        let nr = system.reservoirs.len();
        let nu = system.units.len();
        let nt = problem.mesh.dt.len();
        let nc = problem.case().prices.len();
        variable!(model, 0. <= storage[r in 0..nr,t in 0..=nt] <= 1.);
        variable!(model, flow[g in 0..nu,t in 0..nt] >= 0.);
        variable!(model, power[g in 0..nu,t in 0..nt] >= 0.);
        variable!(model, tunnel[e in 0..system.tunnels.len(),t in 0..nt]);
        variable!(model, withdrawal[e in 0..routing.outlets.len(),t in 0..nt]);
        variable!(model, transfer[k in 0..routing.transfers.len()] >= 0.);
        variable!(model, on[g in 0..nu,j in 0..nc], Bin);
        variable!(model, 0. <= start[g in 0..nu,j in 0..nc] <= 1.);
        variable!(model, 0. <= plant_on[p in 0..system.plants.len(),j in 0..nc] <= 1.);
        let zero: Expr<'m> = Expr::constant(storage[[0, 0]].arena(), 0.).into();
        let flow_scale = commitment::flow_scale(system);

        Self {
            storage,
            flow,
            power,
            tunnel,
            withdrawal,
            transfer,
            on,
            start,
            plant_on,
            zero,
            flow_scale,
            columns: vec![],
            column_bounds: vec![],
        }
    }

    pub fn commitment(
        &mut self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        fixed_unit_commitment: Option<&[Vec<bool>]>,
    ) -> Result<Generation<'m>, Error> {
        let Self {
            on,
            start,
            plant_on,
            power,
            flow,
            columns,
            column_bounds,
            ..
        } = self;
        let (zero, flow_scale) = (self.zero, self.flow_scale);
        let case = problem.case();
        let system = &case.system;
        let (topology, operating, mesh) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
        );
        let nc = case.prices.len();
        let nt = mesh.dt.len();
        let mut value = zero;

        let mut implied_upper = Vec::new();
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
                let stopped = commitment::transition(model, state, previous, started);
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
                let q = flow[[g, t]];
                let first = mesh.cells[j].start;
                if unit.pump_characteristic.is_none() && t != first {
                    constraint!(model, q == flow[[g, first]]);
                }
                let p = power[[g, t]];
                let discharge = problem.unit_discharge_bounds(g, j);
                // The same commitment rows imply a finite box for dual pricing.
                // Keep redundant bounds out of the integer solver's presolve.
                let max_flow = discharge.max / flow_scale;
                let max_power = limits.power.max / power_scale;
                implied_upper.push((q.var_id().unwrap().index(), max_flow.max(0.)));
                implied_upper.push((p.var_id().unwrap().index(), max_power.max(0.)));
                commitment::capacity(
                    model,
                    state,
                    [q, p],
                    discharge,
                    limits.power,
                    [flow_scale, power_scale],
                );
                columns.push((q * flow_scale).into());
                column_bounds.push(Bounds::new(0., discharge.max.max(0.)));
                unit_flow.push((q * flow_scale).into());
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
        let plant_states: Vec<Vec<Expr<'m>>> = topology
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
        let reserve = if problem.data.reserves.groups.is_empty() {
            None
        } else {
            let reserve = crate::reserves::allocate(problem, model, &all_on, None, zero)?;
            crate::reserves::constrain_power(
                problem,
                model,
                &reserve,
                &all_on,
                &plant_states,
                &all_power,
                zero,
            );
            value = value + reserve.value;
            Some(reserve)
        };
        let operating_rows = OperatingExpressions {
            flow: mesh.means(&all_flow, zero)?,
            power: mesh.means(&all_power, zero)?,
            on: all_on,
            starts: all_start,
            stops: all_stop,
            plant_on: plant_states,
        };
        constrain(model, case, topology, operating, &operating_rows);
        Ok(Generation {
            implied_upper,
            value,
            flow: all_flow,
            power: all_power,
            operating: operating_rows,
            reserve,
        })
    }

    pub fn routing(
        &mut self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
    ) -> Result<(), Error> {
        let Self {
            tunnel,
            withdrawal,
            transfer,
            columns,
            column_bounds,
            ..
        } = self;
        let (zero, flow_scale) = (self.zero, self.flow_scale);
        let system = &problem.case().system;
        let (topology, operating, mesh, routing) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
            &problem.routing,
        );
        let nt = mesh.dt.len();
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
                let source = problem.node_head_bounds(a, j);
                let target = problem.node_head_bounds(b, j);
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
                    let reachable = flow.bounds(column_bounds);
                    let range = Bounds::new(reachable.min.max(0.), reachable.max.max(0.));
                    model.set_bounds(fraction, range.min / flow_scale, range.max / flow_scale)?;
                    let release = linear_expression(flow, columns, zero);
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
                    let reachable = flow.bounds(column_bounds);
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
                    let release = linear_expression(flow, columns, zero);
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

        Ok(())
    }

    /// Tie only outfall commands, and only within the current candidate blocks.
    pub(super) fn candidate_controls(
        &self,
        problem: &PreparedProblem<'_>,
        model: &Model,
        cuts: &[usize],
        warm: Option<&Controls>,
    ) -> Result<(), Error> {
        let nc = problem.mesh.cells.len();
        for (g, outfall) in problem.data.topology.unit_outfalls.iter().enumerate() {
            if outfall.is_some() {
                for w in cuts.windows(2) {
                    let first = w[0];
                    for j in first + 1..w[1] {
                        constraint!(model, self.on[[g, j]] == self.on[[g, first]]);
                        constraint!(
                            model,
                            self.flow[[g, problem.mesh.cells[j].start]]
                                == self.flow[[g, problem.mesh.cells[first].start]]
                        );
                    }
                }
            }
            if let Some(warm) = warm {
                for j in 0..nc {
                    model.set_initial(self.on[[g, j]], f64::from(warm.commitment[g][j]))?;
                    for t in problem.mesh.cells[j].clone() {
                        model.set_initial(
                            self.flow[[g, t]],
                            warm.unit_flow[g][j] / self.flow_scale,
                        )?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Project the change in arrival rate onto unit commitments. The original
    /// volume constraints remain in force for the actual flow decisions.
    fn constrain_storage_swings(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        path: &[(f64, crate::numerics::LinearForm)],
        capacity: f64,
    ) {
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        let units = &problem.data.operating.units;
        for [(a, left), (b, middle), (c, right)] in path.array_windows() {
            // Subtract the chord through the outer volumes. This cancels
            // all held local rates and both hydraulic endpoint variables.
            let fraction = (b - a) / (c - a);
            let mut deviation = middle.clone();
            deviation.add_scaled(left, fraction - 1.);
            deviation.add_scaled(right, -fraction);
            let domain = deviation.bounds(&self.column_bounds);
            if domain.min >= -capacity && domain.max <= capacity {
                continue;
            }

            // Enclose the deviation conditional on which machines run.
            // Unit columns are first, with one row per common hydraulic step.
            let mut lower = self.zero + deviation.constant;
            let mut upper = lower;
            for (&k, &weight) in &deviation.coefficients {
                let (active, flow) = if let Some(unit) = units.get(k / nt) {
                    let j = mesh.interval[k % nt];
                    (self.zero + self.on[[k / nt, j]], unit[j].flow)
                } else {
                    (self.zero + 1., self.column_bounds[k])
                };
                let lo = weight * flow.min;
                let hi = weight * flow.max;
                lower = lower + active * lo.min(hi);
                upper = upper + active * lo.max(hi);
            }
            // The conditional interval must intersect [-capacity, capacity].
            if domain.max > capacity {
                constraint!(model, lower / capacity <= 1.);
            }
            if domain.min < -capacity {
                constraint!(model, upper / capacity >= -1.);
            }
        }
    }

    pub fn water_balance(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        sample_interior_storage: bool,
    ) -> Result<relaxation::StorageDomains, Error> {
        let Self {
            storage,
            flow,
            tunnel,
            columns,
            column_bounds,
            ..
        } = self;
        let (zero, flow_scale) = (self.zero, self.flow_scale);
        let case = problem.case();
        let system = &case.system;
        let (topology, operating, mesh, routing) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
            &problem.routing,
        );
        let nr = system.reservoirs.len();
        let nc = case.prices.len();
        let nt = mesh.dt.len();
        let storage_domains = relaxation::StorageDomains::new(problem, column_bounds)?;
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
                    net = net + flow[[g, t]] * sign;
                }
                for &(e, sign) in &topology.tunnel_incidence[node] {
                    net = net + tunnel[[e, t]] * sign;
                }
                if node < nr {
                    let range =
                        system.reservoirs[node].storage.max - system.reservoirs[node].storage.min;
                    let inflow = operating.reservoirs[node].inflow[mesh.interval[t]];
                    let river = linear_expression(&routing.reservoir_net[node][t], columns, zero);
                    let change = (storage[[node, t + 1]] - storage[[node, t]])
                        * (range / (3600. * mesh.dt[t]) / flow_scale);
                    constraint!(model, change == net + (river + inflow) / flow_scale);
                    if !sample_interior_storage {
                        // The candidate model supplies whole-path inequalities instead.
                        continue;
                    }
                    let volume = &system.reservoirs[node].storage;
                    let bounds = operating.reservoirs[node].interval_storage[mesh.interval[t]];
                    self.constrain_storage_swings(
                        problem,
                        model,
                        &routing.storage_shape[node][t],
                        range,
                    );
                    for (fraction, correction) in &routing.storage_shape[node][t] {
                        if *fraction > 0. && *fraction < 1. {
                            let state = storage[[node, t]] * (1. - fraction)
                                + storage[[node, t + 1]] * *fraction
                                + linear_expression(correction, columns, zero) / range;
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
                // Many transport cells carry convex combinations of bounded
                // upstream releases. Omit only rows implied by their domains.
                let capacity = operating.river_capacity[r][interval];
                let domain = rate.bounds(column_bounds);
                if domain.max <= capacity && (!signed || domain.min >= -capacity) {
                    continue;
                }
                let limit = capacity / flow_scale;
                let rate = linear_expression(rate, columns, zero) / flow_scale;
                constraint!(model, rate <= limit);
                if signed {
                    constraint!(model, rate >= -limit);
                }
            }
        }
        Ok(storage_domains)
    }

    pub fn power_envelopes(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &[Vec<Bounds>],
    ) -> Vec<Vec<Option<curves::Conversion>>> {
        let Self { flow, power, .. } = self;
        let flow_scale = self.flow_scale;
        let system = &problem.case().system;
        let (topology, operating, mesh) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
        );
        let nu = system.units.len();
        let nt = mesh.dt.len();
        let mut conversion = vec![vec![None; nt]; nu];
        for (g, unit) in system.units.iter().enumerate() {
            let (a, b) = topology.unit_nodes[g];
            let power_scale = unit.power.max.max(1.);
            for (t, &j) in mesh.interval.iter().enumerate() {
                let limits = &operating.units[g][j];
                let head = problem.unit_head_from_nodes(g, j, domains[t][a], domains[t][b]);
                let q = flow[[g, t]];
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
                    p >= q * (per_discharge.min * flow_scale / power_scale)
                );
                if per_discharge.max.is_finite() {
                    constraint!(
                        model,
                        p <= q * (per_discharge.max * flow_scale / power_scale)
                    );
                }
            }
        }
        conversion
    }

    /// Convert a master solution to commands held for each operating interval.
    pub fn controls(
        &self,
        problem: &PreparedProblem<'_>,
        search: Search<'_>,
        result: &SolverResult,
        reserve: Option<ReserveVariables<'m>>,
        coupled_controls: Option<(
            hydraulics::CoupledNetwork<'m>,
            hydraulics::PressureVariables<'m>,
        )>,
    ) -> Result<Option<Controls>, Error> {
        let Some(best) = result.best() else {
            return Ok(None);
        };
        let Self {
            flow,
            on,
            withdrawal,
            ..
        } = self;
        let flow_scale = self.flow_scale;
        let system = &problem.case().system;
        let (operating, mesh, routing) = (&problem.data.operating, &problem.mesh, &problem.routing);
        let nc = problem.case().prices.len();
        let mut controls = match search {
            Search::Improve(schedule, _) => schedule.controls()?,
            Search::Bound(..) | Search::Tighten(..) => return Ok(None),
            Search::Cold => Controls {
                head_guess: None,
                reserve_capacity: None,
                commitment: vec![vec![false; nc]; system.units.len()],
                unit_flow: vec![vec![0.; nc]; system.units.len()],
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
        // A partial solution may still supply a useful dual bound. A
        // missing primal value must never turn into a command to shut down.
        let read = |expr: Expr<'_>| best.value(expr.var_id()?).filter(|v| v.is_finite());
        for g in 0..system.units.len() {
            for j in 0..nc {
                let Some(on_value) = read(on[[g, j]].into()) else {
                    return Ok(None);
                };
                let state = on_value > 0.5;
                controls.commitment[g][j] = state;
                controls.unit_flow[g][j] = if state {
                    let limits = operating.units[g][j].flow;
                    let duration = mesh.duration[j];
                    let mut mean = 0.;
                    for t in mesh.cells[j].clone() {
                        let Some(q) = read(flow[[g, t]].into()) else {
                            return Ok(None);
                        };
                        mean += q * flow_scale * (mesh.dt[t] / duration);
                    }
                    mean.clamp(limits.min, limits.max)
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
                        let Some(q) = read(withdrawal[[k, t]].into()) else {
                            return Ok(None);
                        };
                        controls.river_opening[r][j] =
                            (q * flow_scale / net).clamp(gate.min, gate.max);
                    }
                }
            }
        }
        if let Some((coupled, pressure)) = coupled_controls {
            let evaluate = |expr: Expr<'_>| {
                result
                    .value_of(expr)
                    .ok()
                    .flatten()
                    .filter(|v| v.is_finite())
            };
            let head = pressure
                .node
                .iter()
                .map(|row| row.iter().map(|&h| evaluate(h)).collect())
                .collect::<Option<Vec<Vec<_>>>>();
            if let Some(head) = head {
                controls.head_guess = Some(crate::HeadGuess {
                    grid: mesh.grid.clone(),
                    head,
                });
            }

            for (e, row) in coupled.tunnel_opening.iter().enumerate() {
                for (j, &expr) in row.iter().enumerate() {
                    let Some(value) = evaluate(expr) else {
                        return Ok(None);
                    };
                    controls.tunnel_opening[e][j] = operating.tunnels[e][j]
                        .positions
                        .iter()
                        .map(|gate| gate.opening)
                        .min_by(|a, b| (a - value).abs().total_cmp(&(b - value).abs()))
                        .unwrap();
                }
            }
            for (k, row) in coupled.outlet_opening.iter().enumerate() {
                let river = routing.outlets[k];
                for (j, &expr) in row.iter().enumerate() {
                    let Some(value) = evaluate(expr) else {
                        return Ok(None);
                    };
                    let bounds = operating.river_gate[river][j];
                    controls.river_opening[river][j] = value.clamp(bounds.min, bounds.max);
                }
            }
        }
        controls.reserve_capacity = reserve.map(|reserve| {
            crate::reserves::read_capacity(&reserve.ids(), |id| best.value(id).unwrap_or(f64::NAN))
        });
        Ok(Some(controls))
    }
}
