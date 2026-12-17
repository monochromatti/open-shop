//! Mixed-integer linear model that proposes discrete controls.
//!
//! Indices: reservoirs `r`, junctions `n`, units `g`, plants `p`, tunnels `e`,
//! river outlets `k`, transfers `f`, operating intervals `t = 0..T` on the
//! input price grid. Water is conserved exactly. Heads, outlet laws and energy
//! conversion are linearized at a reference trajectory `x₀` (the previous
//! schedule, or the initial state). The objective is an estimate, not a bound.
//!
//! ```text
//! Variables (stored scaled; q̄ = flow_scale, P̄_g = max(P_g, 1))
//!   V[r,t] ∈ [0,1]    storage as a fraction of usable volume     t = 0..=T
//!   q[g,t] ≥ 0        unit discharge / q̄
//!   P[g,t] ≥ 0        electrical power / P̄_g
//!   E[g,t]            energy revenue estimate / 1000
//!   Q[e,t]            tunnel flow / q̄
//!   R[k,t]            outlet withdrawal / q̄
//!   α[k,t] ∈ [0,1]    outlet gate opening
//!   F[f] ≥ 0          routed transfer / q̄
//!   z[g,t] ∈ {0,1}    unit on;   y[g,t] ∈ [0,1] unit start
//!   w[e,t,i] ∈ {0,1}  tunnel gate position i
//!   s[d,t] ∈ {0,1}    river operating state
//!
//! maximize  Σ 1000 E − startup and shutdown costs − gate movement
//!           + water value − observation, soft-limit and transition costs
//! subject to
//!   transfer        F within the affine enclosure of each delay fraction at x₀
//!   release         routed release ≤ river capacity
//!   gate position   Σ_i w[e,t,i] = 1,   Σ_i w q_min(i) ≤ Q[e,t] ≤ Σ_i w q_max(i)
//!   water balance   ΔV_r (V[r,t+1] − V[r,t]) / (3600 Δt) = inflow + incident flows + arrivals
//!   storage path    V_min ≤ interior transport-knot storage ≤ V_max
//!   junction        Σ incident flows = 0
//!   outlet law      R = α F(h₀) + F'(h₀) α₀ (h − h₀)       (level-curve laws: Δh form)
//!   level band      floor ≤ level/100 ≤ floor + Δ
//!   gross head      big-M on (1 − z) and (1 − y) around operating head limits
//!   capacity        z q_min ≤ q ≤ z q_max,   z P_min ≤ P ≤ z P_max
//!   conversion      a q ≤ P ≤ b q   (power per discharge over the head range)
//!   startup         y ≥ z_t − z_{t−1},   y ≤ z_t,   y ≤ 1 − z_{t−1}
//!   energy value    E ≤ price κ(x₀) q,   E ≤ price P
//!   plant on        z_g ≤ u_p ≤ Σ_g z_g
//!   no-good cut     Σ_{x̄=1} (1 − x) + Σ_{x̄=0} x ≥ 1   for every excluded assignment
//!   gate movement   m ≥ |opening_t − opening_{t−1}|
//! ```
//!
//! Interlocks, soft limits, reserves and operating restrictions add the rows
//! of their own modules. Rows are added in the order above.

use super::{DiscreteControls, Proposal};
use crate::{
    Bounds, Error, PreparedProblem, ReferenceLevel, RiverLaw, UnitMode,
    hydraulics::{machine, physics},
    operation::equations::{OperatingExpressions, constrain as constrain_operation},
    optimization::{commitment, nlp::linear_expression},
    river::TransferEquation,
};
use oximo::{expr::VarId, prelude::*};

type Matrix<'m> = IndexedVar<'m, (usize, usize)>;
type Rows<'m> = Vec<Vec<Expr<'m>>>;

/// Reference point for every linearization, read from the previous schedule.
pub(super) struct Reference {
    pub point: Option<Proposal>,
    /// Unit power averaged over operating intervals, MW.
    pub power: Option<Vec<Vec<f64>>>,
}

/// The built model and the variables needed to read a proposal.
pub(super) struct ProposalModel<'m> {
    flow_scale: f64,
    nt: usize,
    storage: Matrix<'m>,
    flow: Matrix<'m>,
    tunnel: Matrix<'m>,
    withdrawal: Matrix<'m>,
    opening: Matrix<'m>,
    on: Matrix<'m>,
    position: IndexedVar<'m, usize>,
    river_state: Matrix<'m>,
    reserve: Option<crate::reserves::CapacityIds>,
}

/// Head and gate expressions shared by later constraint families.
struct Gates<'m> {
    /// One-hot position weights `w[e][t][i]`; a single position has weight 1.
    weights: Vec<Rows<'m>>,
    /// Gate opening `Σ_i w opening(i)`.
    opening: Rows<'m>,
    /// Gate open indicator `Σ_{opening(i) > 0} w`.
    open: Rows<'m>,
}

/// Mean reservoir levels over each interval, linear in storage.
struct Levels<'m> {
    mean: Rows<'m>,
    reference: Vec<Vec<f64>>,
}

/// Shared inputs of every constraint family.
struct Formulation<'a, 'm> {
    m: &'m Model,
    problem: &'a PreparedProblem<'a>,
    previous: Option<&'a Proposal>,
    zero: Expr<'m>,
    flow_scale: f64,
    nt: usize,
}

impl<'m> ProposalModel<'m> {
    pub fn build<'a>(
        problem: &'a PreparedProblem<'a>,
        m: &'m Model,
        reference: &'a Reference,
        excluded: &[DiscreteControls],
        seed_commitment: bool,
    ) -> Result<Self, Error> {
        let s = &problem.case().system;
        let routing = &problem.routing;
        let (nr, nu, nt) = (
            s.reservoirs.len(),
            s.units.len(),
            problem.case().prices.len(),
        );
        let no = routing.outlets.len();
        variable!(m, 0.0 <= storage[r in 0..nr, t in 0..nt + 1] <= 1.0);
        variable!(m, flow[g in 0..nu, t in 0..nt] >= 0.0);
        variable!(m, power[g in 0..nu, t in 0..nt] >= 0.0);
        variable!(m, energy_value[g in 0..nu, t in 0..nt]);
        variable!(m, tunnel[e in 0..s.tunnels.len(), t in 0..nt]);
        variable!(m, withdrawal[k in 0..no, t in 0..nt]);
        variable!(m, 0. <= opening[k in 0..no, t in 0..nt] <= 1.);
        variable!(m, on[g in 0..nu, t in 0..nt], Bin);
        variable!(m, 0.0 <= start[g in 0..nu, t in 0..nt] <= 1.0);
        let f = Formulation {
            m,
            problem,
            previous: reference.point.as_ref(),
            zero: Expr::constant(storage[[0, 0]].arena(), 0.).into(),
            flow_scale: commitment::flow_scale(s),
            nt,
        };

        let mut columns = f.primary_columns(&flow, &tunnel, &withdrawal)?;
        let reference_columns = f.transfers(&mut columns);
        problem.observations.constrain(m, &columns, f.zero);
        let nd = problem.observations.domains.len();
        variable!(m, river_state[d in 0..nd, t in 0..nt], Bin);
        variable!(m, 0. <= river_start[d in 0..nd, t in 0..nt] <= 1.);
        let river_transition_cost = problem.observations.constrain_states(
            m,
            &columns,
            &expressions(&river_state, nd, nt),
            &expressions(&river_start, nd, nt),
            f.zero,
        );
        f.release_capacity(&columns);
        let (gates, position) = f.gate_positions(&tunnel)?;
        f.water_balance(&storage, &flow, &tunnel, &columns)?;
        f.junction_balance(&flow, &tunnel);
        let levels = f.mean_levels(&storage);
        f.outlet_laws(&withdrawal, &opening, &levels)?;
        f.level_bands(&storage, &columns, &reference_columns)?;
        let (mut units, unit_revenue) = f.units(
            reference,
            &storage,
            &levels,
            [&flow, &power, &energy_value, &on, &start],
            seed_commitment,
        )?;
        units.plant_on = f.plant_states(&on, &units.on);
        problem
            .data
            .interlocks
            .constrain(m, &units.on, &gates.open, f.zero, nt);
        let mut revenue = unit_revenue - f.soft_limits(&storage, &units)?;
        let reserve = if problem.data.reserves.groups.is_empty() {
            None
        } else {
            let reserve = crate::reserves::allocate(problem, m, &units.on, None, f.zero)?;
            crate::reserves::constrain_power(
                problem,
                m,
                &reserve,
                &units.on,
                &units.plant_on,
                &units.power,
                f.zero,
            );
            revenue = revenue + reserve.value;
            Some(reserve.ids())
        };
        constrain_operation(
            m,
            problem.case(),
            &problem.data.topology,
            &problem.data.operating,
            &units,
        );
        for assignment in excluded {
            f.exclude(assignment, &on, &gates.weights, &river_state);
        }
        if let Some(point) = &reference.point {
            f.hint(&point.controls, &on, &position, &river_state)?;
        }
        revenue = revenue - f.gate_movement(&gates.opening);
        revenue = revenue + linear_expression(&problem.water_value, &columns, f.zero);
        revenue = revenue - problem.observations.cost(m, &columns, f.zero, None)?;
        revenue = revenue - river_transition_cost;
        objective!(m, Max, revenue / 1000.);
        Ok(Self {
            flow_scale: f.flow_scale,
            nt,
            storage,
            flow,
            tunnel,
            withdrawal,
            opening,
            on,
            position,
            river_state,
            reserve,
        })
    }

    /// Read the discrete assignment of one solution.
    pub fn controls(
        &self,
        problem: &PreparedProblem<'_>,
        value: impl Fn(Expr<'m>) -> Result<f64, Error>,
    ) -> Result<DiscreteControls, Error> {
        let (nu, nt) = (problem.case().system.units.len(), self.nt);
        let binary = |x: &Matrix<'m>, i: usize| {
            (0..nt)
                .map(|t| value(x[[i, t]].into()).map(|v| v > 0.5))
                .collect::<Result<Vec<_>, _>>()
        };
        let unit_on = (0..nu)
            .map(|g| binary(&self.on, g))
            .collect::<Result<_, _>>()?;
        let mut index = 0;
        let gate_position = problem
            .data
            .operating
            .tunnels
            .iter()
            .map(|row| {
                row.iter()
                    .map(|interval| {
                        if interval.positions.len() == 1 {
                            return Ok(0);
                        }
                        let values = (index..index + interval.positions.len())
                            .map(|j| value(self.position[[j]].into()))
                            .collect::<Result<Vec<_>, _>>()?;
                        index += interval.positions.len();
                        Ok(values
                            .iter()
                            .enumerate()
                            .max_by(|(_, a), (_, b)| a.total_cmp(b))
                            .unwrap()
                            .0)
                    })
                    .collect::<Result<Vec<_>, Error>>()
            })
            .collect::<Result<_, _>>()?;
        let river_on = (0..problem.observations.domains.len())
            .map(|d| binary(&self.river_state, d))
            .collect::<Result<_, _>>()?;
        Ok(DiscreteControls {
            unit_on,
            gate_position,
            river_on,
        })
    }

    /// Read the continuous trajectory of one solution in physical units.
    /// Heads come from the hydraulic laws at the proposed storage and flows.
    pub fn proposal(
        &self,
        problem: &PreparedProblem<'_>,
        previous: Option<&Proposal>,
        controls: DiscreteControls,
        value: impl Fn(Expr<'m>) -> Result<f64, Error>,
        reserve_value: impl Fn(VarId) -> f64,
    ) -> Result<Proposal, Error> {
        let (case, routing, topology) = (problem.case(), &problem.routing, &problem.data.topology);
        let s = &case.system;
        let (nr, nu, nt) = (s.reservoirs.len(), s.units.len(), self.nt);
        let scaled = |x: &Matrix<'m>, i: usize, scale: f64| {
            (0..nt)
                .map(|t| Ok(scale * value(x[[i, t]].into())?))
                .collect::<Result<Vec<_>, Error>>()
        };
        let storage = (0..nr)
            .map(|r| {
                let volume = &s.reservoirs[r].storage;
                (0..=nt)
                    .map(|t| {
                        Ok(volume.min
                            + value(self.storage[[r, t]].into())? * (volume.max - volume.min))
                    })
                    .collect::<Result<Vec<_>, Error>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let flow = (0..nu)
            .map(|g| scaled(&self.flow, g, self.flow_scale))
            .collect::<Result<Vec<_>, _>>()?;
        let tunnel_flow = (0..s.tunnels.len())
            .map(|e| scaled(&self.tunnel, e, self.flow_scale))
            .collect::<Result<Vec<_>, _>>()?;
        let mut river_withdrawal = vec![vec![0.; nt]; s.rivers.len()];
        let mut river_opening = vec![vec![0.; nt]; s.rivers.len()];
        for (k, &r) in routing.outlets.iter().enumerate() {
            river_withdrawal[r] = scaled(&self.withdrawal, k, self.flow_scale)?;
            river_opening[r] = scaled(&self.opening, k, 1.)?;
        }
        let initial = problem.initial_heads();
        let junction_head = (nr..nr + s.junctions.len())
            .map(|n| previous.map_or_else(|| vec![initial[n]; nt], |p| p.head[n].clone()))
            .collect();
        let mut columns = routing.primary_column_values(&flow, &tunnel_flow, &river_withdrawal);
        routing.complete_columns(&mut columns);
        let head = crate::hydraulics::hydraulic_heads(
            case,
            routing,
            &problem.layout,
            &storage,
            &columns,
            junction_head,
        );
        Ok(Proposal {
            grid: case.grid.clone(),
            time: problem.layout.schedule_time(topology),
            transport_substeps: routing.transport_substeps,
            controls,
            storage,
            flow,
            tunnel_flow,
            river_withdrawal,
            river_opening,
            head,
            reserve_capacity: self
                .reserve
                .as_ref()
                .map(|ids| crate::reserves::read_capacity(ids, reserve_value)),
        })
    }
}

impl<'a, 'm> Formulation<'a, 'm> {
    /// Routing columns `x` in m³/s: unit flows, tunnel flows, outlet withdrawals.
    /// Transfers append their columns in [`Self::transfers`].
    fn primary_columns(
        &self,
        flow: &Matrix<'m>,
        tunnel: &Matrix<'m>,
        withdrawal: &Matrix<'m>,
    ) -> Result<Vec<Expr<'m>>, Error> {
        let (s, routing, operating) = self.data();
        let (nt, scale) = (self.nt, self.flow_scale);
        let mut columns = Vec::new();
        for g in 0..s.units.len() {
            for t in 0..nt {
                columns.push((flow[[g, t]] * scale).into());
            }
        }
        for e in 0..s.tunnels.len() {
            for t in 0..nt {
                columns.push((tunnel[[e, t]] * scale).into());
            }
        }
        for (k, &e) in routing.outlets.iter().enumerate() {
            for t in 0..nt {
                let capacity = operating.river_capacity[e][t];
                let lower = if s.rivers[e].law.is_delta() {
                    -capacity / scale
                } else {
                    0.
                };
                self.m
                    .set_bounds(withdrawal[[k, t]], lower, capacity / scale)?;
                columns.push((withdrawal[[k, t]] * scale).into());
            }
        }
        Ok(columns)
    }

    /// Each routed share `F[f]` stays within the affine enclosure of its
    /// delay fraction around the reference flow. The shares of one release
    /// sum to at most the release; conservation eliminates the last share.
    /// Returns the reference value of every column, transfers included.
    fn transfers(&self, columns: &mut Vec<Expr<'m>>) -> Vec<f64> {
        let (m, zero, scale) = (self.m, self.zero, self.flow_scale);
        let routing = &self.problem.routing;
        variable!(m, transfer[f in 0..routing.transfers.len()] >= 0.);
        let mut reference = self.reference_columns();
        let mut partition = zero;
        for (f, equation) in routing.transfers.iter().enumerate() {
            let share = transfer[[f]];
            match equation {
                TransferEquation::Linear { flow } => {
                    reference.push(flow.value(&reference));
                    let release = linear_expression(flow, columns, zero);
                    constraint!(m, share == release / scale);
                }
                TransferEquation::Fraction {
                    flow,
                    fraction,
                    partition_end,
                } => {
                    let d = fraction.data(flow.value(&reference));
                    reference.push(d.value);
                    let release = linear_expression(flow, columns, zero);
                    partition = partition + share;
                    if *partition_end {
                        constraint!(m, partition <= release / scale);
                        partition = zero;
                    }
                    for slope in [0., d.gradient[0]] {
                        let bounds = fraction.affine_residual_bounds(slope);
                        let residual = share - release * (slope / scale);
                        constraint!(m, residual >= bounds.min / scale);
                        constraint!(m, residual <= bounds.max / scale);
                    }
                }
            }
            columns.push((share * scale).into());
        }
        reference
    }

    /// Reference values of the routing columns; zero without a previous schedule.
    fn reference_columns(&self) -> Vec<f64> {
        let routing = &self.problem.routing;
        self.previous
            .map_or(vec![0.; routing.primary_columns], |p| {
                routing.primary_column_values(&p.flow, &p.tunnel_flow, &p.river_withdrawal)
            })
    }

    /// Every routed release within the river capacity of its interval.
    fn release_capacity(&self, columns: &[Expr<'m>]) {
        let (m, zero, scale) = (self.m, self.zero, self.flow_scale);
        let (case, operating) = (self.problem.case(), &self.problem.data.operating);
        for (i, series) in self.problem.routing.releases.iter().enumerate() {
            for (k, rate) in series.rates.iter().enumerate() {
                let t = case
                    .grid
                    .partition_point(|time| *time <= series.grid[k])
                    .saturating_sub(1)
                    .min(self.nt - 1);
                let release = linear_expression(rate, columns, zero);
                constraint!(m, release / scale <= operating.river_capacity[i][t] / scale);
            }
        }
    }

    /// One gate position per tunnel and interval, and the tunnel flow range it
    /// allows. Monotone storage curves enclose every interval head, so
    /// inverting the signed tunnel loss gives a discharge range per position.
    fn gate_positions(
        &self,
        tunnel: &Matrix<'m>,
    ) -> Result<(Gates<'m>, IndexedVar<'m, usize>), Error> {
        let (m, zero, scale) = (self.m, self.zero, self.flow_scale);
        let (problem, topology) = (self.problem, &self.problem.data.topology);
        let operating = &problem.data.operating;
        let choices: usize = operating
            .tunnels
            .iter()
            .flatten()
            .filter(|p| p.positions.len() > 1)
            .map(|p| p.positions.len())
            .sum();
        variable!(m, position[i in 0..choices], Bin);
        let mut gates = Gates {
            weights: Vec::new(),
            opening: Vec::new(),
            open: Vec::new(),
        };
        let mut index = 0;
        for (e, intervals) in operating.tunnels.iter().enumerate() {
            let (mut weights_row, mut opening_row, mut open_row) = (vec![], vec![], vec![]);
            let (source, target) = topology.tunnel_nodes[e];
            for (t, interval) in intervals.iter().enumerate() {
                let weights: Vec<Expr<'m>> = if interval.positions.len() == 1 {
                    vec![zero + 1.]
                } else {
                    let row = (index..index + interval.positions.len())
                        .map(|i| position[[i]].into())
                        .collect();
                    index += interval.positions.len();
                    row
                };
                let sum = weights.iter().fold(zero, |sum, &w| sum + w);
                constraint!(m, sum == 1.);
                let open = interval
                    .positions
                    .iter()
                    .zip(&weights)
                    .filter(|(p, _)| p.opening > 0.)
                    .fold(zero, |sum, (_, w)| sum + *w);
                let opening = interval
                    .positions
                    .iter()
                    .zip(&weights)
                    .fold(zero, |sum, (p, w)| sum + *w * p.opening);
                let heads = (
                    problem.node_head_bounds(source, t),
                    problem.node_head_bounds(target, t),
                );
                let lower_capacity = if topology.tunnel_outfalls[e].is_some() {
                    0.
                } else {
                    -interval.capacity
                };
                let (mut lower, mut upper) = (zero, zero);
                for (&selected, law) in weights.iter().zip(&interval.positions) {
                    if law.opening > 0. {
                        let flows = physics::tunnel_discharge_bounds(
                            heads.0,
                            heads.1,
                            law.resistance,
                            Bounds::new(lower_capacity, interval.capacity),
                        );
                        lower = lower + selected * (flows.min / scale);
                        upper = upper + selected * (flows.max / scale);
                    }
                }
                m.set_bounds(
                    tunnel[[e, t]],
                    lower_capacity / scale,
                    interval.capacity / scale,
                )?;
                constraint!(m, tunnel[[e, t]] >= lower);
                constraint!(m, tunnel[[e, t]] <= upper);
                open_row.push(open);
                weights_row.push(weights);
                opening_row.push(opening);
            }
            gates.open.push(open_row);
            gates.weights.push(weights_row);
            gates.opening.push(opening_row);
        }
        Ok((gates, position))
    }

    /// Reservoir storage bounds, volume-change limits, the water balance on
    /// each interval and storage bounds at interior transport knots.
    fn water_balance(
        &self,
        storage: &Matrix<'m>,
        flow: &Matrix<'m>,
        tunnel: &Matrix<'m>,
        columns: &[Expr<'m>],
    ) -> Result<(), Error> {
        let (m, zero, scale) = (self.m, self.zero, self.flow_scale);
        let (s, routing, operating) = self.data();
        let (grid, topology) = (&self.problem.case().grid, &self.problem.data.topology);
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            let limits = &operating.reservoirs[r];
            let base = reservoir.storage.min;
            let range = reservoir.storage.max - base;
            for (t, bounds) in limits.storage.iter().enumerate() {
                m.set_bounds(
                    storage[[r, t]],
                    (bounds.min - base) / range,
                    (bounds.max - base) / range,
                )?;
            }
            m.fix(storage[[r, 0]], (reservoir.initial_storage - base) / range)?;
            for t in 0..self.nt {
                let change = (storage[[r, t + 1]] - storage[[r, t]]) * range;
                if let Some(up) = limits.volume_change[t].up {
                    constraint!(m, change <= up);
                }
                if let Some(down) = limits.volume_change[t].down {
                    constraint!(m, -change <= down);
                }
                let mut net = zero + limits.inflow[t];
                for &(g, sign) in &topology.incidence[r] {
                    net = net + flow[[g, t]] * (sign * scale);
                }
                for &(e, sign) in &topology.tunnel_incidence[r] {
                    net = net + tunnel[[e, t]] * (sign * scale);
                }
                net = net + linear_expression(&routing.reservoir_net[r][t], columns, zero);
                let seconds = 3600. * (grid[t + 1] - grid[t]);
                constraint!(
                    m,
                    (storage[[r, t + 1]] - storage[[r, t]]) * (range / seconds) / scale
                        - net / scale
                        == 0.
                );
                let interval = limits.interval_storage[t];
                for (fraction, correction) in &routing.storage_shape[r][t] {
                    if *fraction > 0. && *fraction < 1. {
                        let volume = storage[[r, t]] * (1. - fraction)
                            + storage[[r, t + 1]] * *fraction
                            + linear_expression(correction, columns, zero) / range;
                        constraint!(m, volume >= (interval.min - base) / range);
                        constraint!(m, volume <= (interval.max - base) / range);
                    }
                }
            }
        }
        Ok(())
    }

    /// Junctions store no water: incident unit and tunnel flows sum to zero.
    fn junction_balance(&self, flow: &Matrix<'m>, tunnel: &Matrix<'m>) {
        let (m, zero) = (self.m, self.zero);
        let s = &self.problem.case().system;
        let topology = &self.problem.data.topology;
        for n in s.reservoirs.len()..s.reservoirs.len() + s.junctions.len() {
            for t in 0..self.nt {
                let mut net = zero;
                for &(g, sign) in &topology.incidence[n] {
                    net = net + flow[[g, t]] * sign;
                }
                for &(e, sign) in &topology.tunnel_incidence[n] {
                    net = net + tunnel[[e, t]] * sign;
                }
                constraint!(m, net == 0.);
            }
        }
    }

    /// Interval-mean reservoir level, linearized in the two storage endpoints
    /// at the reference. Dispatch reconstructs the coupled tunnel pressures.
    fn mean_levels(&self, storage: &Matrix<'m>) -> Levels<'m> {
        let s = &self.problem.case().system;
        let nr = s.reservoirs.len();
        let mut levels = Levels {
            mean: vec![vec![self.zero; nr]; self.nt],
            reference: vec![vec![0.; nr]; self.nt],
        };
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            let range = reservoir.storage.max - reservoir.storage.min;
            for t in 0..self.nt {
                let (a, b) = self.previous.map_or(
                    (reservoir.initial_storage, reservoir.initial_storage),
                    |p| (p.storage[r][t], p.storage[r][t + 1]),
                );
                let d = reservoir.level.mean_data(a, b);
                levels.reference[t][r] = d.value;
                levels.mean[t][r] = self.zero
                    + d.value
                    + (storage[[r, t]] * range + reservoir.storage.min - a) * d.gradient[0]
                    + (storage[[r, t + 1]] * range + reservoir.storage.min - b) * d.gradient[1];
            }
        }
        levels
    }

    /// Outlet withdrawal `R = α F(h₀) + F'(h₀) α₀ (h − h₀)`. A level-curve
    /// law instead linearizes the flow in the head difference and reference level.
    fn outlet_laws(
        &self,
        withdrawal: &Matrix<'m>,
        opening: &Matrix<'m>,
        levels: &Levels<'m>,
    ) -> Result<(), Error> {
        let (m, zero, scale) = (self.m, self.zero, self.flow_scale);
        let (s, routing, operating) = self.data();
        let reservoir = |name: &str| s.reservoirs.iter().position(|r| r.name == name).unwrap();
        for (k, &e) in routing.outlets.iter().enumerate() {
            let river = &s.rivers[e];
            let source = reservoir(&river.source);
            for t in 0..self.nt {
                let gate = operating.river_gate[e][t];
                m.set_bounds(opening[[k, t]], gate.min, gate.max)?;
                let h0 = levels.reference[t][source];
                let h = levels.mean[t][source];
                let outflow: Expr<'m> = match &river.law {
                    RiverLaw::Delta { curve, reference } => {
                        let target = reservoir(&river.target);
                        let other0 = levels.reference[t][target];
                        let other = levels.mean[t][target];
                        let (level0, level) = match reference {
                            ReferenceLevel::Upstream => (h0, h),
                            ReferenceLevel::Downstream => (other0, other),
                        };
                        let d = curve.data(h0 - other0, level0);
                        m.fix(opening[[k, t]], 0.)?;
                        zero + d.value
                            + (h - other - (h0 - other0)) * d.gradient[0]
                            + (level - level0) * d.gradient[1]
                    }
                    law => {
                        let full = law.outlet_flow(
                            h0,
                            1.,
                            operating.river_capacity[e][t],
                            operating.river_inflow[e][t],
                        )?;
                        let slope = match law {
                            RiverLaw::Orifice {
                                coefficient, crest, ..
                            } if h0 > *crest => coefficient / (2. * (h0 - crest).sqrt()),
                            RiverLaw::Weir {
                                coefficient, crest, ..
                            } if h0 > *crest => 1.5 * coefficient * (h0 - crest).sqrt(),
                            RiverLaw::Level { curve } => {
                                curve.mean_data(h0, h0).gradient.iter().sum()
                            }
                            _ => 0.,
                        };
                        let opening0 = self
                            .previous
                            .map_or((gate.min + gate.max) / 2., |p| p.river_opening[e][t]);
                        opening[[k, t]] * full + (h - h0) * (slope * opening0)
                    }
                };
                constraint!(m, withdrawal[[k, t]] - outflow / scale == 0.);
            }
        }
        Ok(())
    }

    /// Level-band windows: every sampled level lies within `max_change` above
    /// a common floor, in hectometres. Levels are linearized at the reference.
    fn level_bands(
        &self,
        storage: &Matrix<'m>,
        columns: &[Expr<'m>],
        reference_columns: &[f64],
    ) -> Result<(), Error> {
        let (m, zero) = (self.m, self.zero);
        let s = &self.problem.case().system;
        let bands = &self.problem.level_windows.bands;
        variable!(m, band_floor[b in 0..bands.len()]);
        for (b, band) in bands.iter().enumerate() {
            let i = band.reservoir;
            let r = &s.reservoirs[i];
            let range = r.storage.max - r.storage.min;
            m.set_bounds(
                band_floor[[b]],
                band.floor.min / 100.,
                band.floor.max / 100.,
            )?;
            for point in &band.points {
                let (t, fraction) = (point.interval, point.fraction);
                let volume = ((storage[[i, t]] * (1. - fraction) + storage[[i, t + 1]] * fraction)
                    * range
                    + r.storage.min)
                    + linear_expression(&point.correction, columns, zero);
                let v0 = self.previous.map_or(r.initial_storage, |p| {
                    p.storage[i][t] * (1. - fraction) + p.storage[i][t + 1] * fraction
                }) + point.correction.value(reference_columns);
                let d = r.level.mean_data(v0, v0);
                let level = (volume - v0) * (d.gradient[0] + d.gradient[1]) + d.value;
                constraint!(m, level / 100. - band_floor[[b]] >= 0.);
                constraint!(m, level / 100. - band_floor[[b]] <= band.max_change / 100.);
            }
        }
        Ok(())
    }

    /// Commitment, capacity, conversion, startup and energy-value rows of
    /// every unit and interval. Variables are `[q, P, E, z, y]`. Returns the
    /// unit quantities in physical units, without plant states, and the
    /// estimated revenue net of startup and shutdown costs.
    fn units(
        &self,
        reference: &Reference,
        storage: &Matrix<'m>,
        levels: &Levels<'m>,
        [flow, power, energy_value, on, start]: [&Matrix<'m>; 5],
        seed_commitment: bool,
    ) -> Result<(OperatingExpressions<'m>, Expr<'m>), Error> {
        let (m, zero, scale) = (self.m, self.zero, self.flow_scale);
        let (problem, case) = (self.problem, self.problem.case());
        let (s, topology, operating) = (
            &case.system,
            &problem.data.topology,
            &problem.data.operating,
        );
        let nr = s.reservoirs.len();
        let initial = problem.initial_heads();
        let mut units = OperatingExpressions {
            power: vec![],
            flow: vec![],
            on: vec![],
            starts: vec![],
            stops: vec![],
            plant_on: vec![],
        };
        let mut revenue = zero;
        for (g, unit) in s.units.iter().enumerate() {
            let (a, b) = topology.unit_nodes[g];
            let (mut powers, mut flows, mut states, mut starts, mut stops) =
                (vec![], vec![], vec![], vec![], vec![]);
            for t in 0..self.nt {
                let limits = &operating.units[g][t];
                if let Some(fixed) = case.commitment.get(&unit.name) {
                    m.fix(on[[g, t]], if fixed[t] { 1. } else { 0. })?;
                } else if seed_commitment {
                    // Continuing the incoming status has no startup transitions.
                    // SCIP completes the remaining variables and can discard an
                    // infeasible hint without restricting the search.
                    m.set_initial(on[[g, t]], f64::from(unit.operation.initial_on))?;
                    m.set_initial(start[[g, t]], 0.)?;
                }

                // Linearized conversion κ(x₀) in MW per m³/s at the reference.
                let plant = &s.plants[topology.unit_plants[g]];
                let total_flow = topology.plant_units[topology.unit_plants[g]]
                    .iter()
                    .map(|&j| {
                        self.previous
                            .map_or((s.units[j].flow.min + s.units[j].flow.max) / 2., |p| {
                                p.flow[j][t]
                            })
                    })
                    .sum::<f64>();
                let outlet = self
                    .previous
                    .map_or(initial[b], |p| p.head[b][t])
                    .max(plant.outlet_head_floor.unwrap_or(f64::NEG_INFINITY));
                let tailwater = plant
                    .tailwater_curve
                    .as_ref()
                    .map_or(0., |c| c.extended_value(total_flow));
                let q0 = self
                    .previous
                    .map_or((unit.flow.min + unit.flow.max) / 2., |p| p.flow[g][t])
                    .clamp(unit.flow.min, unit.flow.max);
                let head = ((self.previous.map_or(initial[a], |p| p.head[a][t])
                    - outlet
                    - tailwater
                    - unit.loss_factor * q0 * q0)
                    * unit.mode.power_sign())
                .clamp(unit.head.min, unit.head.max);
                let eta = machine::hydraulic_efficiency(unit, q0, head);
                let conversion = match unit.mode {
                    UnitMode::Pump => 0.00981 * head / (eta * unit.motor_efficiency),
                    UnitMode::Generate => {
                        let p0 = reference
                            .power
                            .as_ref()
                            .map_or((unit.power.min + unit.power.max) / 2., |p| p[g][t])
                            .clamp(unit.power.min, unit.power.max);
                        let electrical = unit
                            .generator_efficiency_curve
                            .as_ref()
                            .map_or(1., |c| c.extended_value(p0));
                        0.00981 * head * eta * electrical
                    }
                };

                // Gross head limits apply only while running (z) or starting (y).
                if let Some(gross) = &topology.gross_heads[g] {
                    let interval_level = |node: usize| {
                        if node < nr {
                            levels.mean[t][node]
                        } else {
                            zero + s.boundaries[node - nr - s.junctions.len()].head
                        }
                    };
                    let head = (interval_level(gross.source) - interval_level(gross.target))
                        * unit.mode.power_sign();
                    if let Some(lo) = limits.gross_head_min {
                        let relaxed = (lo - gross.range.min).max(0.);
                        constraint!(m, head / 100. >= (lo - relaxed * (1. - on[[g, t]])) / 100.);
                    }
                    if let Some(hi) = limits.gross_head_max {
                        let relaxed = (gross.range.max - hi).max(0.);
                        constraint!(m, head / 100. <= (hi + relaxed * (1. - on[[g, t]])) / 100.);
                    }
                    if let Some(lo) = limits.startup_gross_head_min {
                        let vertex_level = |node: usize| {
                            if node < nr {
                                let r = &s.reservoirs[node];
                                let volume = self
                                    .previous
                                    .map_or(r.initial_storage, |p| p.storage[node][t]);
                                let d = r.level.mean_data(volume, volume);
                                zero + d.value
                                    + (storage[[node, t]] * (r.storage.max - r.storage.min)
                                        + r.storage.min
                                        - volume)
                                        * (d.gradient[0] + d.gradient[1])
                            } else {
                                zero + s.boundaries[node - nr - s.junctions.len()].head
                            }
                        };
                        let initial = (vertex_level(gross.source) - vertex_level(gross.target))
                            * unit.mode.power_sign();
                        let relaxed = (lo - gross.range.min).max(0.);
                        constraint!(
                            m,
                            initial / 100. >= (lo - relaxed * (1. - start[[g, t]])) / 100.
                        );
                    }
                }

                let power_scale = unit.power.max.max(1.);
                let (q, p) = (flow[[g, t]], power[[g, t]]);
                commitment::capacity(
                    m,
                    on[[g, t]],
                    [q, p],
                    problem.unit_discharge_bounds(g, t),
                    limits.power,
                    [scale, power_scale],
                );
                let per_discharge = machine::power_per_discharge_bounds(
                    unit,
                    limits.flow,
                    problem.unit_head_bounds(g, t),
                );
                constraint!(m, p >= q * (scale * per_discharge.min / power_scale));
                if per_discharge.max.is_finite() {
                    constraint!(m, p <= q * (scale * per_discharge.max / power_scale));
                }
                let previous_on = if t == 0 {
                    zero + f64::from(unit.operation.initial_on)
                } else {
                    on[[g, t - 1]].into()
                };
                let stop = commitment::transition(m, on[[g, t]], previous_on, start[[g, t]]);
                powers.push((p * power_scale).into());
                flows.push((q * scale).into());
                states.push(on[[g, t]].into());
                starts.push(start[[g, t]].into());
                stops.push(stop);

                // Score the lower of the reference and bounded power revenues.
                // A poor reference changes the score without ruling out a schedule.
                let price =
                    unit.mode.power_sign() * case.prices[t] * (case.grid[t + 1] - case.grid[t])
                        / 1000.;
                let estimate = energy_value[[g, t]];
                constraint!(m, estimate <= q * (scale * conversion * price));
                constraint!(m, estimate <= p * (power_scale * price));
                revenue = revenue + estimate * 1000.
                    - start[[g, t]] * limits.startup_cost
                    - stop * limits.shutdown_cost;
            }
            units.power.push(powers);
            units.flow.push(flows);
            units.on.push(states);
            units.starts.push(starts);
            units.stops.push(stops);
        }
        Ok((units, revenue))
    }

    /// Plant on state `u_p` with `z_g ≤ u_p ≤ Σ_g z_g`. A one-unit plant uses
    /// its unit binary.
    fn plant_states(&self, on: &Matrix<'m>, unit_on: &Rows<'m>) -> Rows<'m> {
        let (m, zero) = (self.m, self.zero);
        let plants = &self.problem.data.topology.plant_units;
        let groups = plants.iter().filter(|units| units.len() != 1).count();
        variable!(m, 0.0 <= plant_on[p in 0..groups, t in 0..self.nt] <= 1.0);
        let mut states = Vec::new();
        let mut p = 0;
        for members in plants {
            if let [g] = members.as_slice() {
                states.push(unit_on[*g].clone());
                continue;
            }
            let mut row = Vec::new();
            for t in 0..self.nt {
                let sum = members.iter().fold(zero, |sum, &g| sum + on[[g, t]]);
                for &g in members {
                    constraint!(m, plant_on[[p, t]] >= on[[g, t]]);
                }
                constraint!(m, plant_on[[p, t]] <= sum);
                row.push(plant_on[[p, t]].into());
            }
            states.push(row);
            p += 1;
        }
        states
    }

    /// Soft-limit penalty on storage, linearized level, power and flow.
    fn soft_limits(
        &self,
        storage: &Matrix<'m>,
        units: &OperatingExpressions<'m>,
    ) -> Result<Expr<'m>, Error> {
        let case = self.problem.case();
        if case.soft_constraints.is_empty() {
            return Ok(self.zero);
        }
        let reservoirs = &case.system.reservoirs;
        let volumes: Rows<'m> = reservoirs
            .iter()
            .enumerate()
            .map(|(r, reservoir)| {
                let range = reservoir.storage.max - reservoir.storage.min;
                (0..=self.nt)
                    .map(|t| (storage[[r, t]] * range + reservoir.storage.min).into())
                    .collect()
            })
            .collect();
        let levels: Rows<'m> = reservoirs
            .iter()
            .enumerate()
            .map(|(r, reservoir)| {
                (0..=self.nt)
                    .map(|t| {
                        let v0 = self
                            .previous
                            .map_or(reservoir.initial_storage, |p| p.storage[r][t]);
                        let d = reservoir.level.mean_data(v0, v0);
                        (volumes[r][t] - v0) * (d.gradient[0] + d.gradient[1]) + d.value
                    })
                    .collect()
            })
            .collect();
        self.problem.data.soft_limits.constrain(
            self.m,
            &volumes,
            &levels,
            &units.power,
            &units.flow,
            self.zero,
        )
    }

    /// No-good cut: the Hamming distance to an excluded assignment is at least one.
    fn exclude(
        &self,
        assignment: &DiscreteControls,
        on: &Matrix<'m>,
        weights: &[Rows<'m>],
        river_state: &Matrix<'m>,
    ) {
        let distance = |x: Expr<'m>, chosen: bool| if chosen { 1. - x } else { x };
        let mut difference = self.zero;
        for (g, row) in assignment.unit_on.iter().enumerate() {
            for (t, &state) in row.iter().enumerate() {
                difference = difference + distance(on[[g, t]].into(), state);
            }
        }
        for (e, row) in weights.iter().enumerate() {
            for (t, weights) in row.iter().enumerate() {
                difference = difference + 1. - weights[assignment.gate_position[e][t]];
            }
        }
        for (d, row) in assignment.river_on.iter().enumerate() {
            for (t, &state) in row.iter().enumerate() {
                difference = difference + distance(river_state[[d, t]].into(), state);
            }
        }
        constraint!(self.m, difference >= 1.);
    }

    /// Offer the reference's discrete controls to SCIP as a partial solution.
    /// SCIP completes the continuous variables, and discards the hint if the
    /// linearization or a no-good cut makes it infeasible.
    fn hint(
        &self,
        controls: &DiscreteControls,
        on: &Matrix<'m>,
        position: &IndexedVar<'m, usize>,
        river_state: &Matrix<'m>,
    ) -> Result<(), Error> {
        let m = self.m;
        let case = self.problem.case();
        for (g, unit) in case.system.units.iter().enumerate() {
            if case.commitment.contains_key(&unit.name) {
                continue;
            }
            for (t, &state) in controls.unit_on[g].iter().enumerate() {
                m.set_initial(on[[g, t]], f64::from(state))?;
            }
        }
        let mut index = 0;
        for (e, row) in self.problem.data.operating.tunnels.iter().enumerate() {
            for (t, interval) in row.iter().enumerate() {
                if interval.positions.len() == 1 {
                    continue;
                }
                for i in 0..interval.positions.len() {
                    let chosen = i == controls.gate_position[e][t];
                    m.set_initial(position[[index + i]], f64::from(chosen))?;
                }
                index += interval.positions.len();
            }
        }
        for (d, row) in controls.river_on.iter().enumerate() {
            for (t, &state) in row.iter().enumerate() {
                m.set_initial(river_state[[d, t]], f64::from(state))?;
            }
        }
        Ok(())
    }

    /// Gate movement `m ≥ |opening_t − opening_{t−1}|` and its cost.
    fn gate_movement(&self, opening: &Rows<'m>) -> Expr<'m> {
        let (m, zero) = (self.m, self.zero);
        let tunnels = &self.problem.case().system.tunnels;
        let moving: Vec<_> = tunnels
            .iter()
            .enumerate()
            .filter_map(|(e, t)| (t.gate_adjustment_cost > 0.).then_some(e))
            .collect();
        variable!(m, 0. <= movement[k in 0..moving.len(), t in 0..self.nt] <= 1.);
        let mut cost = zero;
        for (k, &e) in moving.iter().enumerate() {
            for t in 0..self.nt {
                let prior = if t == 0 {
                    zero + tunnels[e].initial_opening.unwrap_or(tunnels[e].opening)
                } else {
                    opening[e][t - 1]
                };
                let change = opening[e][t] - prior;
                constraint!(m, movement[[k, t]] >= change);
                constraint!(m, movement[[k, t]] >= -change);
                cost = cost + movement[[k, t]] * tunnels[e].gate_adjustment_cost;
            }
        }
        cost
    }

    fn data(
        &self,
    ) -> (
        &'a crate::HydroSystem,
        &'a crate::river::Routing,
        &'a crate::operation::data::OperatingData,
    ) {
        (
            &self.problem.case().system,
            &self.problem.routing,
            &self.problem.data.operating,
        )
    }
}

fn expressions<'m>(x: &Matrix<'m>, rows: usize, columns: usize) -> Rows<'m> {
    (0..rows)
        .map(|i| (0..columns).map(|j| Expr::from(x[[i, j]])).collect())
        .collect()
}
