//! The linear master: storage, flows, routing, water balance and unit
//! commitment on the hydraulic grid.
//!
//! Indices: units `g`, plants `p`, reservoirs `r`, tunnels `e`, rivers `i`,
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
//!   R[i,t]            river withdrawal  / q̄, held over j for controlled gates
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

use crate::numerics::accuracy::LINEAR;
use crate::{
    Bounds, Error, PreparedProblem,
    operation::limit_equations::{OperatingExpressions, constrain},
    optimization::{Var, bound::StorageDomains, commitment, nlp::linear_expression, rows},
    reserves::ReserveVariables,
    river::DischargeColumns,
};
use oximo::prelude::*;
use std::ops::Range;

type Matrix<'m> = IndexedVar<'m, (usize, usize)>;

pub(crate) struct Master<'m> {
    pub(crate) storage: Matrix<'m>,
    pub(crate) tunnel: Matrix<'m>,
    /// By river. Empty for a river that starts at a junction.
    pub(crate) withdrawal: Vec<Vec<Var<'m>>>,
    pub(crate) flow: Matrix<'m>,
    pub(crate) power: Matrix<'m>,
    pub(crate) transfer: IndexedVar<'m, usize>,
    pub(crate) on: Matrix<'m>,
    pub(crate) start: Matrix<'m>,
    pub(crate) plant_on: Matrix<'m>,
    /// By lake and vertex, see `bound::timing`.
    pub(crate) leads: Vec<Vec<Expr<'m>>>,
    lead_value: Expr<'m>,
    pub(crate) zero: Expr<'m>,
    pub(crate) flow_scale: f64,
    pub(crate) columns: Vec<Expr<'m>>,
    pub(crate) column_bounds: Vec<Bounds>,
}

/// Continuous quantities use hydraulic steps. Commitment and operating
/// expressions are indexed by the input schedule's operating intervals.
pub(crate) struct Generation<'m> {
    pub(crate) implied_upper: Vec<(usize, f64)>,
    /// Energy revenue `Σ price P Δt` at the master's power variables.
    pub(crate) energy: Expr<'m>,
    /// Reserve value less startup and shutdown costs.
    pub(crate) value: Expr<'m>,
    pub(crate) power: Vec<Vec<Expr<'m>>>,
    pub(crate) flow: Vec<Vec<Expr<'m>>>,
    pub(crate) operating: OperatingExpressions<'m>,
    pub(crate) reserve: Option<ReserveVariables<'m>>,
}

impl<'m> Master<'m> {
    /// Stored volume at each operating boundary, m³.
    pub(crate) fn vertex_volumes(&self, problem: &PreparedProblem<'_>) -> Vec<Vec<Expr<'m>>> {
        let reservoirs = &problem.case().system.reservoirs;
        reservoirs
            .iter()
            .enumerate()
            .map(|(r, reservoir)| {
                let width = reservoir.storage.max - reservoir.storage.min;
                let vertices = problem.mesh.vertices.iter();
                vertices
                    .map(|&t| (self.storage[[r, t]] * width + reservoir.storage.min).into())
                    .collect()
            })
            .collect()
    }

    pub(crate) fn inventory_value(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
    ) -> Result<Expr<'m>, Error> {
        let scalar =
            linear_expression(&problem.water_value, &self.columns, self.zero) + self.lead_value;
        if !problem.data.terminal.has_envelopes() {
            return Ok(scalar);
        }
        let end = problem.mesh.dt.len();
        let income = problem.data.terminal.income(
            model,
            self.zero,
            |r| {
                let lake = &problem.case().system.reservoirs[r];
                (self.storage[[r, end]] * (lake.storage.max - lake.storage.min)
                    + (lake.storage.min - lake.initial_storage))
                    .into()
            },
            |_| 0.,
        )?;
        Ok(scalar + income)
    }

    /// The columns of the routing equations, in their order, with the rows
    /// that commit units and that route releases down the rivers.
    pub(crate) fn new(
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        fixed_unit_commitment: Option<&[Vec<bool>]>,
    ) -> Result<(Self, Generation<'m>), Error> {
        let mut master = Self::variables(problem, model);
        let generation = master.commitment(problem, model, fixed_unit_commitment)?;
        master.routing(problem, model)?;
        let routing = &problem.routing;
        assert_eq!(
            master.columns.len(),
            routing.discharges.len + routing.transfers.len()
        );
        Ok((master, generation))
    }

    fn variables(problem: &PreparedProblem<'_>, model: &'m Model) -> Self {
        let system = &problem.case().system;
        let routing = &problem.routing;
        let nr = system.reservoirs.len();
        let nu = system.units.len();
        let nt = problem.mesh.dt.len();
        let nc = problem.case().intervals();
        variable!(model, 0. <= storage[r in 0..nr,t in 0..=nt] <= 1.);
        variable!(model, flow[g in 0..nu,t in 0..nt] >= 0.);
        variable!(model, power[g in 0..nu,t in 0..nt] >= 0.);
        variable!(model, tunnel[e in 0..system.tunnels.len(),t in 0..nt]);
        let withdrawal_steps: Vec<_> = routing
            .discharges
            .withdrawals
            .iter()
            .map(Range::len)
            .collect();
        variable!(model, withdrawal[k in 0..withdrawal_steps.iter().sum::<usize>()]);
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
            withdrawal: rows(&withdrawal_steps, |k| withdrawal[[k]]),
            transfer,
            on,
            start,
            plant_on,
            leads: vec![],
            lead_value: zero,
            zero,
            flow_scale,
            columns: vec![],
            column_bounds: vec![],
        }
    }

    fn commitment(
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
        let nc = case.intervals();
        let nt = mesh.dt.len();
        let mut value = zero;
        let mut energy = zero;

        let mut implied_upper = Vec::new();
        let mut all_power = Vec::new();
        let mut all_flow = Vec::new();
        let mut all_on = Vec::new();
        let mut all_start = Vec::new();
        let mut all_stop = Vec::new();
        for (g, unit) in system.units.iter().enumerate() {
            assert_eq!(columns.len(), problem.routing.discharges.units[g].start);
            let power_scale = unit.power.max.max(1.);
            let mut starts = Vec::new();
            let mut stops = Vec::new();
            for j in 0..nc {
                let state = on[[g, j]];
                let previous = if j == 0 {
                    zero + f64::from(operating.unit_states[g].initial.on)
                } else {
                    on[[g, j - 1]].into()
                };
                let started = start[[g, j]];
                let stopped = commitment::transition(model, state, previous, started);
                let limits = &operating.units[g][j];
                let fixed = fixed_unit_commitment.map(|u| u[g][j]).or(limits.forced);
                if let Some(fixed) = fixed {
                    model.fix(state, f64::from(fixed))?;
                }
                let states = &operating.unit_states[g];
                value =
                    value - started * states.startup_cost[j] - stopped * states.shutdown_cost[j];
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
                energy = energy
                    + p * (power_scale * unit.mode.power_sign() * operating.prices[j] * mesh.dt[t]);
            }
            all_power.push(unit_power);
            all_flow.push(unit_flow);
            all_on.push((0..nc).map(|j| on[[g, j]].into()).collect());
            all_start.push(starts);
            all_stop.push(stops);
        }
        let plant_states: Vec<Vec<Expr<'m>>> = topology
            .plants
            .iter()
            .enumerate()
            .map(|(p, plant)| {
                (0..nc)
                    .map(|j| {
                        let state = plant_on[[p, j]];
                        let mut total = zero;
                        for &g in &plant.units {
                            constraint!(model, on[[g, j]] <= state);
                            total = total + on[[g, j]];
                        }
                        constraint!(model, state <= total);
                        state.into()
                    })
                    .collect()
            })
            .collect();
        // A plant starts with its first unit and stops with its last one.
        let priced: Vec<_> = (0..system.plants.len())
            .filter(|&p| operating.plant_states[p].priced())
            .collect();
        variable!(model, 0. <= plant_start[k in 0..priced.len(),j in 0..nc] <= 1.);
        for (k, &p) in priced.iter().enumerate() {
            let states = &operating.plant_states[p];
            for j in 0..nc {
                let previous = if j == 0 {
                    zero + f64::from(states.initial.on)
                } else {
                    plant_on[[p, j - 1]].into()
                };
                let started = plant_start[[k, j]];
                let stopped = commitment::transition(model, plant_on[[p, j]], previous, started);
                value =
                    value - started * states.startup_cost[j] - stopped * states.shutdown_cost[j];
            }
        }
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
            energy,
            value,
            flow: all_flow,
            power: all_power,
            operating: operating_rows,
            reserve,
        })
    }

    fn routing(&mut self, problem: &PreparedProblem<'_>, model: &'m Model) -> Result<(), Error> {
        let Self {
            tunnel,
            withdrawal,
            transfer,
            columns,
            column_bounds,
            ..
        } = self;
        let (zero, flow_scale) = (self.zero, self.flow_scale);
        let (topology, operating, mesh, routing) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
            &problem.routing,
        );
        let nt = mesh.dt.len();
        for (e, intervals) in operating.tunnels.iter().enumerate() {
            assert_eq!(columns.len(), routing.discharges.tunnels[e].start);
            for t in 0..nt {
                let j = mesh.interval[t];
                let interval = &intervals[j];
                let head = |n| problem.node_head_bounds(n, j);
                let bounds = problem.tunnel_flows(e, j, head, interval.flows());
                columns.push((tunnel[[e, t]] * flow_scale).into());
                column_bounds.push(bounds);
            }
        }
        // Narrow tunnel flow ranges to what their junctions can balance, then
        // write the converged bounds onto the model columns once.
        let system = &problem.case().system;
        tighten_junction_flows(
            &topology.unit_incidence,
            &topology.tunnel_incidence,
            topology.nodes.junctions(),
            &routing.discharges,
            nt,
            column_bounds,
        );
        for e in 0..system.tunnels.len() {
            for t in 0..nt {
                let bounds = column_bounds[routing.discharges.tunnel(e, t)];
                model.set_bounds(
                    tunnel[[e, t]],
                    bounds.min / flow_scale,
                    bounds.max / flow_scale,
                )?;
            }
        }
        for (r, row) in withdrawal.iter().enumerate() {
            assert_eq!(columns.len(), routing.discharges.withdrawals[r].start);
            for ((t, &q), &j) in row.iter().enumerate().zip(&mesh.interval) {
                // Only the controllable portion is withdrawn from storage.
                // A single command is held across hydraulic steps.
                let first = mesh.cells[j].start;
                if t != first {
                    constraint!(model, q == row[first]);
                }
                let bounds = Bounds::new(0., operating.greatest_withdrawal(r, j));
                model.set_bounds(q, bounds.min / flow_scale, bounds.max / flow_scale)?;
                columns.push((q * flow_scale).into());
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
                    let pad = LINEAR * reference.max.max(1.);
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

    /// Flow range of tunnel `e` in hydraulic step `t`, over its gate positions.
    pub(crate) fn tunnel_bounds(
        &self,
        problem: &PreparedProblem<'_>,
        e: usize,
        t: usize,
    ) -> Bounds {
        self.column_bounds[problem.routing.discharges.tunnel(e, t)]
    }

    /// Project the change in arrival rate onto unit commitments. The original
    /// volume constraints remain in force for the actual flow decisions.
    fn constrain_storage_swings(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        path: &[(f64, crate::numerics::LinearForm)],
        capacity: f64,
        free: f64,
    ) {
        let discharges = &problem.routing.discharges;
        let units = &problem.data.operating.units;
        for [(a, left), (b, middle), (c, right)] in path.array_windows() {
            // Subtract the chord through the outer volumes. This cancels
            // all held local rates and both hydraulic endpoint variables.
            let fraction = (b - a) / (c - a);
            let capacity = capacity + free * fraction * (c - b);
            let mut deviation = middle.clone();
            deviation.add_scaled(left, fraction - 1.);
            deviation.add_scaled(right, -fraction);
            if crate::optimization::bound::tog('S') {
                continue;
            }
            let domain = deviation.bounds(&self.column_bounds);
            if domain.min >= -capacity && domain.max <= capacity {
                continue;
            }

            // Enclose the deviation conditional on which machines run.
            let mut lower = self.zero + deviation.constant;
            let mut upper = lower;
            for (&k, &weight) in &deviation.coefficients {
                let (active, flow) = if let Some((g, t)) = discharges.unit_at(k) {
                    let j = problem.mesh.interval[t];
                    (self.zero + self.on[[g, j]], units[g][j].flow)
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

    pub(crate) fn water_balance(
        &mut self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        volumes: Option<&[Vec<Bounds>]>,
    ) -> Result<StorageDomains, Error> {
        (self.leads, self.lead_value) =
            crate::optimization::bound::timing::leads(problem, model, self)?;
        let Self {
            storage,
            flow,
            tunnel,
            columns,
            column_bounds,
            ..
        } = &*self;
        let (zero, flow_scale) = (self.zero, self.flow_scale);
        let case = problem.case();
        let system = &case.system;
        let (topology, operating, mesh, routing) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
            &problem.routing,
        );
        let nt = mesh.dt.len();
        let storage_domains = StorageDomains::new(problem, column_bounds, volumes)?;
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
        }
        for node in topology.nodes.balanced() {
            let reservoir = system.reservoirs.get(node);
            for t in 0..nt {
                let mut net = zero;
                for &(g, sign) in &topology.unit_incidence[node] {
                    net = net + flow[[g, t]] * sign;
                }
                for &(e, sign) in &topology.tunnel_incidence[node] {
                    net = net + tunnel[[e, t]] * sign;
                }
                if let Some(reservoir) = reservoir {
                    let volume = &reservoir.storage;
                    let range = volume.max - volume.min;
                    let inflow = operating.reservoirs[node].inflow[mesh.interval[t]];
                    let river = linear_expression(&routing.reservoir_net[node][t], columns, zero)
                        + (self.leads[node][t + 1] - self.leads[node][t]) / (3600. * mesh.dt[t]);
                    let change = (storage[[node, t + 1]] - storage[[node, t]])
                        * (range / (3600. * mesh.dt[t]) / flow_scale);
                    constraint!(model, change == net + (river + inflow) / flow_scale);
                    let bounds = operating.reservoirs[node].interval_storage[mesh.interval[t]];
                    let free = storage_domains.free[node][t];
                    let mut free_mean = zero;
                    for &(g, sign) in &topology.unit_incidence[node] {
                        if system.units[g].pump_characteristic.is_some() {
                            free_mean = free_mean + flow[[g, t]] * (sign * flow_scale);
                        }
                    }
                    for &(e, sign) in &topology.tunnel_incidence[node] {
                        free_mean = free_mean + tunnel[[e, t]] * (sign * flow_scale);
                    }
                    let seconds = 3600. * mesh.dt[t];
                    self.constrain_storage_swings(
                        problem,
                        model,
                        &routing.storage_shape[node][t],
                        range,
                        seconds * (free.max - free.min),
                    );
                    for (fraction, correction) in &routing.storage_shape[node][t] {
                        if *fraction > 0. && *fraction < 1. {
                            let state = storage[[node, t]] * (1. - fraction)
                                + storage[[node, t + 1]] * *fraction
                                + linear_expression(correction, columns, zero) / range;
                            // The free flows reach a volume from the start of the
                            // step, and the volume at its end from there.
                            let (least, most) = (
                                (bounds.min - volume.min) / range,
                                (bounds.max - volume.min) / range,
                            );
                            if crate::optimization::bound::tog('P') {
                                continue;
                            }
                            if free.max > free.min {
                                let (a, b) = (
                                    seconds * fraction / range,
                                    seconds * (1. - fraction) / range,
                                );
                                let (up, down) = if storage_domains.inlet[node] > 0. {
                                    let all = zero + (free.max - free.min);
                                    (all, all)
                                } else {
                                    (free_mean * -1. + free.max, free_mean - free.min)
                                };
                                constraint!(model, state + up * a >= least);
                                constraint!(model, state + down * b >= least);
                                constraint!(model, state - down * a <= most);
                                constraint!(model, state - up * b <= most);
                                continue;
                            }
                            constraint!(model, state >= least);
                            constraint!(model, state <= most);
                        }
                    }
                } else {
                    constraint!(model, net == 0.);
                }
            }
        }
        for (r, release) in routing.releases.iter().enumerate() {
            for (t, rate) in release.rates.iter().enumerate() {
                let j = problem.layout.operating.cell_at(release.grid[t]);
                // Many transport cells carry convex combinations of bounded
                // upstream releases. Omit only rows implied by their domains.
                let capacity = operating.river_capacity[r][j];
                let domain = rate.bounds(column_bounds);
                if domain.max <= capacity {
                    continue;
                }
                let limit = capacity / flow_scale;
                let rate = linear_expression(rate, columns, zero) / flow_scale;
                constraint!(model, rate <= limit);
            }
        }
        Ok(storage_domains)
    }
}

/// Propagates junction water-balance equations onto incident tunnel flow bounds.
fn tighten_junction_flows(
    incidence: &[Vec<(usize, f64)>],
    tunnel_incidence: &[Vec<(usize, f64)>],
    junctions: Range<usize>,
    columns: &DischargeColumns,
    steps: usize,
    column_bounds: &mut [Bounds],
) {
    const MAX_SWEEPS: usize = 32;
    for t in 0..steps {
        for _ in 0..MAX_SWEEPS {
            let mut changed = false;
            for n in junctions.clone() {
                let mut total = Bounds::new(0., 0.);
                for &(g, sign) in &incidence[n] {
                    total = total.add_scaled(sign, column_bounds[columns.unit(g, t)]);
                }
                for &(e, sign) in &tunnel_incidence[n] {
                    total = total.add_scaled(sign, column_bounds[columns.tunnel(e, t)]);
                }
                for &(e, sign) in &tunnel_incidence[n] {
                    let col = columns.tunnel(e, t);
                    let current = column_bounds[col];
                    // `sign * q_e == -(total - sign * q_e)`
                    let rest = Bounds::new(
                        total.min - (sign * current.min).min(sign * current.max),
                        total.max - (sign * current.min).max(sign * current.max),
                    );
                    let allowed = Bounds::new(0., 0.).add_scaled(-sign, rest);
                    let lo = current.min.max(allowed.min);
                    let hi = current.max.min(allowed.max);
                    let tol =
                        crate::numerics::accuracy::LINEAR * (current.max - current.min).max(1.);
                    if lo <= hi && (lo > current.min + tol || hi < current.max - tol) {
                        column_bounds[col] = Bounds::new(lo, hi);
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn junction_balance_tightens_oversized_intake_tunnel_across_hops() {
        // Reservoir 0 -> Junction 1 -> Junction 2 -> Turbine 0 (0..50 m³/s).
        // Both tunnels are rated ±200 m³/s, so junction balance must narrow
        // both to [0, 50] m³/s without allowing reverse flow.
        let mut incidence = vec![vec![], vec![], vec![(0, -1.)]];
        let tunnel_incidence = vec![vec![(0, -1.)], vec![(0, 1.), (1, -1.)], vec![(1, 1.)]];
        let columns = DischargeColumns::new([1], [1, 1], []);
        let mut bounds = vec![
            Bounds::new(0., 50.),     // unit 0
            Bounds::new(-200., 200.), // tunnel 0
            Bounds::new(-200., 200.), // tunnel 1
        ];
        let close = |actual: Bounds, expected: Bounds| {
            assert!(actual.min <= expected.min && actual.max >= expected.max);
            assert!((actual.min - expected.min).abs() < 1e-11);
            assert!((actual.max - expected.max).abs() < 1e-11);
        };
        tighten_junction_flows(
            &incidence,
            &tunnel_incidence,
            1..3,
            &columns,
            1,
            &mut bounds,
        );
        close(bounds[1], Bounds::new(0., 50.));
        close(bounds[2], Bounds::new(0., 50.));

        // Adding a pump (positive sign into J2, 0..30 m³/s) allows up to 30 m³/s reverse flow.
        incidence[2].push((1, 1.));
        let columns = DischargeColumns::new([1, 1], [1, 1], []);
        let mut bounds = vec![
            Bounds::new(0., 50.),     // turbine 0
            Bounds::new(0., 30.),     // pump 1
            Bounds::new(-200., 200.), // tunnel 0
            Bounds::new(-200., 200.), // tunnel 1
        ];
        tighten_junction_flows(
            &incidence,
            &tunnel_incidence,
            1..3,
            &columns,
            1,
            &mut bounds,
        );
        close(bounds[2], Bounds::new(-30., 50.));
        close(bounds[3], Bounds::new(-30., 50.));
    }
}
