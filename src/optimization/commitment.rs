//! Unit and gate proposals with linearized hydraulics and exact water balance.
//! These schedules initialize nonlinear dispatch; their objectives are not bounds
//! on the nonlinear problem. No-good cuts let search change earlier unit and gate decisions.

use crate::{Error, Schedule};
use oximo::{ScipOptions, prelude::*, solvers::Scip};
use std::time::Duration;

#[derive(Clone, PartialEq, Eq)]
pub(crate) struct DiscreteControls {
    pub unit_on: Vec<Vec<bool>>,
    pub gate_position: Vec<Vec<usize>>,
    /// Only reaches with a positive on-state minimum, in prepared domain order.
    pub river_on: Vec<Vec<bool>>,
}
#[derive(Clone)]
pub(crate) struct Proposal {
    pub grid: Vec<f64>,
    pub time: crate::ScheduleTime,
    pub transport_substeps: usize,
    pub controls: DiscreteControls,
    pub storage: Vec<Vec<f64>>,
    pub flow: Vec<Vec<f64>>,
    pub tunnel_flow: Vec<Vec<f64>>,
    pub river_withdrawal: Vec<Vec<f64>>,
    pub river_opening: Vec<Vec<f64>>,
    pub head: Vec<Vec<f64>>,
    pub reserve_capacity: Option<crate::ReserveCapacity>,
}

impl Proposal {
    /// Bounded physical control guesses for reconstruction. This initializes a
    /// nonlinear solve; acceptance still checks the original physical limits.
    pub fn physical_controls(
        &self,
        p: &crate::PreparedProblem<'_>,
    ) -> Result<crate::Controls, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let target = TimeDiscretization::new(&p.case().grid, &self.grid)?;
        let mesh = |grid: &[f64]| TimeDiscretization::new(&p.case().grid, grid);
        let flow = self
            .flow
            .iter()
            .enumerate()
            .map(|(g, row)| mesh(self.time.unit_flow(g))?.mean_row(row, 0.))
            .collect::<Result<Vec<_>, _>>()?;
        let opening = self
            .river_opening
            .iter()
            .enumerate()
            .map(|(e, row)| mesh(self.time.river_withdrawal(e))?.mean_row(row, 0.))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(crate::Controls {
            reserve_capacity: self.reserve_capacity.clone(),
            head_guess: Some(crate::HeadGuess {
                grid: self.grid.clone(),
                head: self
                    .head
                    .iter()
                    .enumerate()
                    .map(|(n, row)| mesh(self.time.node(n))?.project_rates(row, &target))
                    .collect::<Result<Vec<_>, _>>()?,
            }),
            commitment: self.controls.unit_on.clone(),
            unit_flow: flow
                .iter()
                .enumerate()
                .map(|(g, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, &q)| {
                            if self.controls.unit_on[g][t] {
                                let limits = p.data.operating.units[g][t].flow;
                                q.clamp(limits.min, limits.max)
                            } else {
                                0.
                            }
                        })
                        .collect()
                })
                .collect(),
            river_opening: opening
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, &a)| {
                            let limits = p.data.operating.river_gate[e][t];
                            a.clamp(limits.min, limits.max)
                        })
                        .collect()
                })
                .collect(),
            tunnel_opening: p
                .data
                .operating
                .tunnels
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, interval)| {
                            interval.positions[self.controls.gate_position[e][t]].opening
                        })
                        .collect()
                })
                .collect(),
        })
    }
    pub fn from_schedule(
        problem: &crate::PreparedProblem<'_>,
        result: &Schedule,
    ) -> Result<Self, Error> {
        let physical_controls = result.controls()?;
        let release = result
            .river_release
            .iter()
            .enumerate()
            .map(|(e, row)| {
                crate::numerics::time_grid::TimeDiscretization::new(
                    &problem.case().grid,
                    result.time.river_arrival(e),
                )?
                .mean_row(row, 0.)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let gate_position = problem
            .data
            .operating
            .tunnels
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, v)| {
                        v.positions
                            .iter()
                            .position(|p| p.opening == physical_controls.tunnel_opening[e][t])
                    })
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| Error::Model("result contains an undeclared tunnel opening".into()))?;
        Ok(Self {
            controls: DiscreteControls {
                unit_on: physical_controls.commitment,
                gate_position,
                river_on: problem
                    .observations
                    .domains
                    .iter()
                    .map(|d| {
                        release[d.river]
                            .iter()
                            .map(|&q| problem.case().system.rivers[d.river].flow_on(q))
                            .collect()
                    })
                    .collect(),
            },
            grid: result.grid.clone(),
            time: result.time.clone(),
            transport_substeps: result.transport_substeps,
            storage: result.storage.clone(),
            flow: result.unit_flow.clone(),
            tunnel_flow: result.tunnel_flow.clone(),
            river_withdrawal: result.river_withdrawal.clone(),
            river_opening: result.river_opening.clone(),
            head: result.head.clone(),
            reserve_capacity: physical_controls.reserve_capacity,
        })
    }
    /// Transfer a starting trajectory onto the desired time partitions.
    /// Rate projection preserves volume and state interpolation retains common vertices.
    pub fn on_grid(&self, grid: &[f64]) -> Result<std::borrow::Cow<'_, Self>, Error> {
        use std::borrow::Cow;
        if self.grid == grid && self.time.common(grid) {
            return Ok(Cow::Borrowed(self));
        }
        Ok(Cow::Owned(
            self.on_time(grid, &self.time.on_common_grid(grid))?,
        ))
    }
    pub fn on_time(&self, grid: &[f64], time: &crate::ScheduleTime) -> Result<Self, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let mesh = |g: &[f64]| TimeDiscretization::new(g, g);
        let project = |row: &[f64], source: &[f64], target: &[f64]| {
            mesh(source)?.project_rates(row, &mesh(target)?)
        };
        Ok(Self {
            grid: grid.to_vec(),
            time: time.clone(),
            transport_substeps: self.transport_substeps,
            controls: self.controls.clone(),
            storage: self
                .storage
                .iter()
                .enumerate()
                .map(|(r, row)| mesh(self.time.node(r))?.project_states(row, &mesh(time.node(r))?))
                .collect::<Result<Vec<_>, _>>()?,
            flow: self
                .flow
                .iter()
                .enumerate()
                .map(|(g, row)| project(row, self.time.unit_flow(g), time.unit_flow(g)))
                .collect::<Result<Vec<_>, _>>()?,
            tunnel_flow: self
                .tunnel_flow
                .iter()
                .enumerate()
                .map(|(e, row)| project(row, self.time.tunnel(e), time.tunnel(e)))
                .collect::<Result<Vec<_>, _>>()?,
            river_withdrawal: self
                .river_withdrawal
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    project(row, self.time.river_withdrawal(e), time.river_withdrawal(e))
                })
                .collect::<Result<Vec<_>, _>>()?,
            river_opening: self
                .river_opening
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    project(row, self.time.river_withdrawal(e), time.river_withdrawal(e))
                })
                .collect::<Result<Vec<_>, _>>()?,
            head: self
                .head
                .iter()
                .enumerate()
                .map(|(n, row)| project(row, self.time.node(n), time.node(n)))
                .collect::<Result<Vec<_>, _>>()?,
            reserve_capacity: self.reserve_capacity.clone(),
        })
    }
}

pub(crate) fn propose(
    problem: &crate::PreparedProblem<'_>,
    previous: Option<&Schedule>,
    excluded: &[DiscreteControls],
    seconds: f64,
    maximum: usize,
) -> Result<Vec<Proposal>, Error> {
    let (case, topology, routing, operating) = (
        problem.case(),
        &problem.data.topology,
        &problem.routing,
        &problem.data.operating,
    );
    let s = &case.system;
    let (nr, nu, nt) = (s.reservoirs.len(), s.units.len(), case.prices.len());
    let m = Model::new("unit commitment");
    let previous_power = previous
        .map(|s| {
            s.unit_power
                .iter()
                .enumerate()
                .map(|(g, row)| {
                    crate::numerics::time_grid::TimeDiscretization::new(
                        &case.grid,
                        s.time.unit_power(g),
                    )?
                    .mean_row(row, 0.)
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .transpose()?;
    let previous_point = previous
        .map(|s| {
            Proposal::from_schedule(problem, s)?
                .on_grid(&case.grid)
                .map(|p| p.into_owned())
        })
        .transpose()?;
    let previous = previous_point.as_ref();
    variable!(m,0.0<=v[r in 0..nr,t in 0..nt+1]<=1.0);
    variable!(m,q[g in 0..nu,t in 0..nt]>=0.0);
    variable!(m,qt[e in 0..s.tunnels.len(),t in 0..nt]);
    variable!(m,qr[e in 0..routing.outlets.len(),t in 0..nt]);
    variable!(m,on[g in 0..nu,t in 0..nt],Bin);
    let zero = || -> Expr<'_> { Expr::constant(v[[0, 0]].arena(), 0.).into() };
    let flow_scale = s
        .units
        .iter()
        .map(|u| u.flow.max)
        .chain(s.tunnels.iter().map(|e| e.capacity))
        .chain(s.rivers.iter().map(|r| r.capacity))
        .fold(1., f64::max);
    let mut river_columns = Vec::new();
    for u in 0..nu {
        for t in 0..nt {
            river_columns.push(Expr::from(q[[u, t]] * flow_scale));
        }
    }
    for e in 0..s.tunnels.len() {
        for t in 0..nt {
            river_columns.push((qt[[e, t]] * flow_scale).into());
        }
    }
    let outlet_col_base = (nu + s.tunnels.len()) * nt;
    let mut qr_bounds = vec![vec![(0., 0.); nt]; routing.outlets.len()];
    for (k, &e) in routing.outlets.iter().enumerate() {
        for t in 0..nt {
            let lower = if s.rivers[e].law.is_delta() {
                -operating.river_capacity[e][t] / flow_scale
            } else {
                0.
            };
            qr_bounds[k][t] = (lower, operating.river_capacity[e][t] / flow_scale);
            river_columns.push(Expr::from(qr[[k, t]] * flow_scale));
        }
    }
    variable!(m,rf[k in 0..routing.transfers.len()]>=0.);
    let mut reference_columns: Vec<_> = previous.map_or(vec![0.; routing.primary_columns], |p| {
        p.flow
            .iter()
            .flatten()
            .copied()
            .chain(p.tunnel_flow.iter().flatten().copied())
            .chain(
                routing
                    .outlets
                    .iter()
                    .flat_map(|&e| p.river_withdrawal[e].iter().copied()),
            )
            .collect()
    });
    let mut partition = zero();
    for (k, e) in routing.transfers.iter().enumerate() {
        match e {
            crate::river::TransferEquation::Linear { flow } => {
                reference_columns.push(flow.value(&reference_columns));
                let input =
                    crate::optimization::nlp::linear_expression(flow, &river_columns, zero());
                constraint!(m, rf[[k]] == input / flow_scale);
            }
            crate::river::TransferEquation::Fraction {
                flow,
                fraction,
                partition_end,
            } => {
                let q0 = flow.value(&reference_columns);
                let d = fraction.data(q0);
                reference_columns.push(d.value);
                let input =
                    crate::optimization::nlp::linear_expression(flow, &river_columns, zero());
                // Each reference receives a nonnegative share of the same release.
                // The last share is eliminated in the routing equations.
                partition = partition + rf[[k]];
                if *partition_end {
                    constraint!(m, partition <= input / flow_scale);
                    partition = zero();
                }
                for slope in [0., d.gradient[0]] {
                    let bounds = fraction.affine_residual_bounds(slope);
                    let residual = rf[[k]] - input * (slope / flow_scale);
                    constraint!(m, residual >= bounds.min / flow_scale);
                    constraint!(m, residual <= bounds.max / flow_scale);
                }
            }
        }
        river_columns.push((rf[[k]] * flow_scale).into());
    }
    let mut linear_model = crate::optimization::nlp::OximoLinear::new(&m, zero());
    problem.observations.constrain(&mut linear_model, &river_columns);
    let nd = problem.observations.domains.len();
    variable!(m, river_state[k in 0..nd,t in 0..nt], Bin);
    variable!(m, 0. <= river_start[k in 0..nd,t in 0..nt] <= 1.);
    let river_on = (0..nd)
        .map(|k| (0..nt).map(|t| Expr::from(river_state[[k, t]])).collect())
        .collect::<Vec<_>>();
    let river_starts = (0..nd)
        .map(|k| (0..nt).map(|t| Expr::from(river_start[[k, t]])).collect())
        .collect::<Vec<_>>();
    let river_transition_cost = problem.observations.constrain_states(
        &mut linear_model,
        &river_columns,
        &river_on,
        &river_starts,
    );
    for (i, series) in routing.releases.iter().enumerate() {
        for (k, rate) in series.rates.iter().enumerate() {
            let period = case
                .grid
                .partition_point(|time| *time <= series.grid[k])
                .saturating_sub(1)
                .min(nt - 1);
            let cap = operating.river_capacity[i][period];
            if rate.coefficients.is_empty() && rate.constant <= cap + 1e-12 {
                continue;
            }
            if rate.coefficients.len() == 1 {
                let (&col, &coeff) = rate.coefficients.iter().next().unwrap();
                if col >= outlet_col_base && col < outlet_col_base + routing.outlets.len() * nt {
                    let ok = (col - outlet_col_base) / nt;
                    let ot = (col - outlet_col_base) % nt;
                    if coeff > 0. {
                        let bound = (cap - rate.constant) / (coeff * flow_scale);
                        qr_bounds[ok][ot].1 = qr_bounds[ok][ot].1.min(bound);
                        continue;
                    } else if coeff < 0. {
                        let bound = (cap - rate.constant) / (coeff * flow_scale);
                        qr_bounds[ok][ot].0 = qr_bounds[ok][ot].0.max(bound);
                        continue;
                    }
                }
            }
            let release = crate::optimization::nlp::linear_expression(rate, &river_columns, zero());
            constraint!(m, release / flow_scale <= cap / flow_scale);
        }
    }
    let choices: usize = operating
        .tunnels
        .iter()
        .flatten()
        .filter(|p| p.positions.len() > 1)
        .map(|p| p.positions.len())
        .sum();
    variable!(m,position[k in 0..choices],Bin);
    let mut gate_weights = Vec::new();
    let mut gate_opening = Vec::new();
    let mut gate_on = Vec::new();
    let mut index = 0;
    for (e, intervals) in operating.tunnels.iter().enumerate() {
        let mut weights_row = Vec::new();
        let mut opening_row = Vec::new();
        let mut on_row = Vec::new();
        let (source, target) = topology.tunnel_nodes[e];
        for (t, interval) in intervals.iter().enumerate() {
            // Monotone storage curves enclose every interval head, including
            // means of routed, piecewise-linear storage paths. Inverting the
            // signed tunnel loss gives a discharge interval for each gate.
            let (a, b) = (
                problem.node_head_bounds(source, t),
                problem.node_head_bounds(target, t),
            );
            let lower_capacity = if topology.tunnel_outfalls[e].is_some() {
                0.
            } else {
                -interval.capacity
            };
            if interval.positions.len() == 1 {
                let law = &interval.positions[0];
                let (lo, hi) = if law.opening > 0. {
                    let flows = crate::hydraulics::physics::tunnel_discharge_bounds(
                        a,
                        b,
                        law.resistance,
                        crate::Bounds::new(lower_capacity, interval.capacity),
                    );
                    (flows.min, flows.max)
                } else {
                    (0., 0.)
                };
                m.set_bounds(qt[[e, t]], lo / flow_scale, hi / flow_scale)?;
                on_row.push(zero() + if law.opening > 0. { 1. } else { 0. });
                weights_row.push(vec![zero() + 1.]);
                opening_row.push(zero() + law.opening);
                continue;
            }
            let weights: Vec<Expr<'_>> = (index..index + interval.positions.len())
                .map(|j| position[[j]].into())
                .collect();
            index += interval.positions.len();
            let sum = weights.iter().fold(zero(), |sum, &w| sum + w);
            constraint!(m, sum == 1.);
            let open = interval
                .positions
                .iter()
                .zip(&weights)
                .filter(|(p, _)| p.opening > 0.)
                .fold(zero(), |sum, (_, w)| sum + *w);
            let opening = interval
                .positions
                .iter()
                .zip(&weights)
                .fold(zero(), |sum, (p, w)| sum + *w * p.opening);
            let (mut lower, mut upper) = (zero(), zero());
            for (&selected, law) in weights.iter().zip(&interval.positions) {
                if law.opening > 0. {
                    let flows = crate::hydraulics::physics::tunnel_discharge_bounds(
                        a,
                        b,
                        law.resistance,
                        crate::Bounds::new(lower_capacity, interval.capacity),
                    );
                    lower = lower + selected * (flows.min / flow_scale);
                    upper = upper + selected * (flows.max / flow_scale);
                }
            }
            m.set_bounds(
                qt[[e, t]],
                lower_capacity / flow_scale,
                interval.capacity / flow_scale,
            )?;
            constraint!(m, qt[[e, t]] >= lower);
            constraint!(m, qt[[e, t]] <= upper);
            on_row.push(open);
            weights_row.push(weights);
            opening_row.push(opening);
        }
        gate_on.push(on_row);
        gate_weights.push(weights_row);
        gate_opening.push(opening_row);
    }
    for (r, reservoir) in s.reservoirs.iter().enumerate() {
        let range = reservoir.storage.max - reservoir.storage.min;
        for (t, bounds) in operating.reservoirs[r].storage.iter().enumerate() {
            m.set_bounds(
                v[[r, t]],
                (bounds.min - reservoir.storage.min) / range,
                (bounds.max - reservoir.storage.min) / range,
            )?;
        }
        m.fix(
            v[[r, 0]],
            (reservoir.initial_storage - reservoir.storage.min) / range,
        )?;
        for t in 0..nt {
            let change = (v[[r, t + 1]] - v[[r, t]]) * range;
            if let Some(up) = operating.reservoirs[r].volume_change[t].up {
                constraint!(m, change <= up);
            }
            if let Some(down) = operating.reservoirs[r].volume_change[t].down {
                constraint!(m, -change <= down);
            }
            let mut net = zero() + operating.reservoirs[r].inflow[t];
            for &(g, sign) in &topology.incidence[r] {
                net = net + q[[g, t]] * (sign * flow_scale);
            }
            for &(e, sign) in &topology.tunnel_incidence[r] {
                net = net + qt[[e, t]] * (sign * flow_scale);
            }
            net = net
                + crate::optimization::nlp::linear_expression(
                    &routing.reservoir_net[r][t],
                    &river_columns,
                    zero(),
                );
            constraint!(
                m,
                (v[[r, t + 1]] - v[[r, t]]) * (range / (3600. * (case.grid[t + 1] - case.grid[t])))
                    / flow_scale
                    - net / flow_scale
                    == 0.
            );
            for (fraction, correction) in &routing.storage_shape[r][t] {
                if *fraction > 0. && *fraction < 1. {
                    let volume = v[[r, t]] * (1. - fraction)
                        + v[[r, t + 1]] * *fraction
                        + crate::optimization::nlp::linear_expression(
                            correction,
                            &river_columns,
                            zero(),
                        ) / range;
                    constraint!(
                        m,
                        volume
                            >= (operating.reservoirs[r].interval_storage[t].min
                                - reservoir.storage.min)
                                / range
                    );
                    constraint!(
                        m,
                        volume
                            <= (operating.reservoirs[r].interval_storage[t].max
                                - reservoir.storage.min)
                                / range
                    );
                }
            }
        }
    }
    for j in 0..s.junctions.len() {
        for t in 0..nt {
            let node = nr + j;
            let mut net = zero();
            for &(g, sign) in &topology.incidence[node] {
                net = net + q[[g, t]] * sign;
            }
            for &(e, sign) in &topology.tunnel_incidence[node] {
                net = net + qt[[e, t]] * sign;
            }
            constraint!(m, net == 0.);
        }
    }
    let initial_head: Vec<_> = s
        .reservoirs
        .iter()
        .map(|r| r.level.trial_level(r.initial_storage))
        .chain(s.junctions.iter().map(|j| (j.head.min + j.head.max) / 2.))
        .chain(s.boundaries.iter().map(|b| b.head))
        .collect();
    // Affine reservoir heights are used by the remaining level-dependent
    // operating rows. Dispatch reconstructs the coupled tunnel pressures.
    let mut mean_head = vec![vec![zero(); nr]; nt];
    let mut reference_head = vec![vec![0.; nr]; nt];
    for (r, reservoir) in s.reservoirs.iter().enumerate() {
        let range = reservoir.storage.max - reservoir.storage.min;
        for t in 0..nt {
            let (a, b) = previous.map_or(
                (reservoir.initial_storage, reservoir.initial_storage),
                |p| (p.storage[r][t], p.storage[r][t + 1]),
            );
            let d = reservoir.level.mean_data(a, b);
            reference_head[t][r] = d.value;
            mean_head[t][r] = zero()
                + d.value
                + (v[[r, t]] * range + reservoir.storage.min - a) * d.gradient[0]
                + (v[[r, t + 1]] * range + reservoir.storage.min - b) * d.gradient[1];
        }
    }
    #[derive(Clone, Copy)]
    enum OutletGate {
        Fixed(f64),
        Scaled { coeff: f64, lo: f64, hi: f64 },
        Var(usize),
    }
    let n_ga: usize = routing
        .outlets
        .iter()
        .map(|&e| {
            if matches!(
                s.rivers[e].law,
                crate::RiverLaw::Delta { .. } | crate::RiverLaw::Controlled
            ) {
                0
            } else {
                (0..nt)
                    .filter(|&t| {
                        let gate = operating.river_gate[e][t];
                        (gate.max - gate.min).abs() > 1e-12
                    })
                    .count()
            }
        })
        .sum();
    variable!(m, ga[k in 0..n_ga]);
    let mut ga_cursor = 0;
    let mut outlet_gates = vec![Vec::new(); routing.outlets.len()];
    for (k, &e) in routing.outlets.iter().enumerate() {
        let river = &s.rivers[e];
        let source = s
            .reservoirs
            .iter()
            .position(|r| r.name == river.source)
            .unwrap();
        let mut gates_row = Vec::with_capacity(nt);
        for t in 0..nt {
            let gate = operating.river_gate[e][t];
            let (mut lo, mut hi) = qr_bounds[k][t];
            let h0 = reference_head[t][source];
            let h = mean_head[t][source];
            let flow: Option<Expr<'_>> = match &river.law {
                crate::RiverLaw::Delta { curve, reference } => {
                    let target = s
                        .reservoirs
                        .iter()
                        .position(|r| r.name == river.target)
                        .unwrap();
                    let other0 = reference_head[t][target];
                    let other = mean_head[t][target];
                    let (ref0, href) = match reference {
                        crate::ReferenceLevel::Upstream => (h0, h),
                        crate::ReferenceLevel::Downstream => (other0, other),
                    };
                    let d = curve.data(h0 - other0, ref0);
                    gates_row.push(OutletGate::Fixed(0.));
                    Some(
                        zero()
                            + d.value
                            + (h - other - (h0 - other0)) * d.gradient[0]
                            + (href - ref0) * d.gradient[1],
                    )
                }
                crate::RiverLaw::Controlled => {
                    let coefficient = river.law.outlet_flow(
                        h0,
                        1.,
                        operating.river_capacity[e][t],
                        operating.river_inflow[e][t],
                    )?;
                    lo = lo.max(gate.min * coefficient / flow_scale);
                    hi = hi.min(gate.max * coefficient / flow_scale);
                    gates_row.push(if (gate.max - gate.min).abs() <= 1e-12 {
                        OutletGate::Fixed(gate.min)
                    } else {
                        OutletGate::Scaled {
                            coeff: coefficient,
                            lo: gate.min,
                            hi: gate.max,
                        }
                    });
                    None
                }
                _ => {
                    let coefficient = river.law.outlet_flow(
                        h0,
                        1.,
                        operating.river_capacity[e][t],
                        operating.river_inflow[e][t],
                    )?;
                    let slope = match &river.law {
                        crate::RiverLaw::Orifice {
                            coefficient, crest, ..
                        } if h0 > *crest => coefficient / (2. * (h0 - crest).sqrt()),
                        crate::RiverLaw::Weir {
                            coefficient, crest, ..
                        } if h0 > *crest => 1.5 * coefficient * (h0 - crest).sqrt(),
                        crate::RiverLaw::Level { curve } => {
                            curve.mean_data(h0, h0).gradient.iter().sum()
                        }
                        _ => 0.,
                    };
                    let g0 = previous.map_or((gate.min + gate.max) / 2., |p| p.river_opening[e][t]);
                    let gate_expr: Expr<'_> = if (gate.max - gate.min).abs() <= 1e-12 {
                        gates_row.push(OutletGate::Fixed(gate.min));
                        zero() + gate.min
                    } else {
                        let idx = ga_cursor;
                        ga_cursor += 1;
                        m.set_bounds(ga[[idx]], gate.min, gate.max)?;
                        gates_row.push(OutletGate::Var(idx));
                        ga[[idx]].into()
                    };
                    Some(gate_expr * coefficient + (h - h0) * (slope * g0))
                }
            };
            if lo <= hi {
                m.set_bounds(qr[[k, t]], lo, hi)?;
            } else {
                m.set_bounds(qr[[k, t]], hi, hi)?;
                constraint!(m, qr[[k, t]] >= lo);
            }
            if let Some(flow) = flow {
                constraint!(m, qr[[k, t]] - flow / flow_scale == 0.);
            }
        }
        outlet_gates[k] = gates_row;
    }
    variable!(m,band_floor[k in 0..problem.level_windows.bands.len()]);
    for (k, band) in problem.level_windows.bands.iter().enumerate() {
        let i = band.reservoir;
        let r = &s.reservoirs[i];
        let range = r.storage.max - r.storage.min;
        m.set_bounds(
            band_floor[[k]],
            band.floor.min / 100.,
            band.floor.max / 100.,
        )?;
        for point in &band.points {
            let (t, fraction) = (point.interval, point.fraction);
            let volume = ((v[[i, t]] * (1. - fraction) + v[[i, t + 1]] * fraction) * range
                + r.storage.min)
                + crate::optimization::nlp::linear_expression(
                    &point.correction,
                    &river_columns,
                    zero(),
                );
            let v0 = previous.map_or(r.initial_storage, |p| {
                p.storage[i][t] * (1. - fraction) + p.storage[i][t + 1] * fraction
            }) + point.correction.value(&reference_columns);
            let d = r.level.mean_data(v0, v0);
            let level = (volume - v0) * (d.gradient[0] + d.gradient[1]) + d.value;
            constraint!(m, level / 100. - band_floor[[k]] >= 0.);
            constraint!(m, level / 100. - band_floor[[k]] <= band.max_change / 100.);
        }
    }
    let has_reserves = !problem.data.reserves.groups.is_empty();
    let has_soft = !case.soft_constraints.is_empty();
    let plant_needs_power: Vec<bool> = (0..s.plants.len())
        .map(|p| {
            has_reserves
                || has_soft
                || (0..nt).any(|t| {
                    let pl = &operating.plants[p][t];
                    let unit_p_max: f64 = topology.plant_units[p]
                        .iter()
                        .map(|&g| operating.units[g][t].power.max)
                        .sum();
                    let (ru, rd) = crate::operation::equations::plant_power_ramp_active(
                        topology, operating, p, t,
                    );
                    pl.fixed_power.is_some()
                        || pl.power.min > 0.
                        || pl.power.max < unit_p_max - 1e-12
                        || ru
                        || rd
                })
        })
        .collect();
    let plant_needs_on: Vec<bool> = (0..s.plants.len())
        .map(|p| {
            has_reserves
                || !topology.plant_commitment[p].is_empty()
                || (0..nt).any(|t| {
                    let pl = &operating.plants[p][t];
                    pl.forced.is_some() || pl.flow.min > 0. || pl.power.min > 0.
                })
        })
        .collect();
    let unit_needs_power: Vec<bool> = (0..nu)
        .map(|g| {
            plant_needs_power[topology.unit_plants[g]]
                || (0..nt).any(|t| {
                    let ul = &operating.units[g][t];
                    let (ru, rd) = crate::operation::equations::unit_power_ramp_active(
                        &s.units[g],
                        operating,
                        g,
                        t,
                    );
                    ul.fixed_power.is_some() || ru || rd
                })
        })
        .collect();
    struct UnitIntervalLinear {
        coefficient: f64,
        flow_limits: crate::Bounds,
        power_per_discharge: crate::Bounds,
        q_lo: f64,
        q_hi: f64,
        eff_coeff: f64,
        price: f64,
        need_p: bool,
        need_start: bool,
        has_power_ramp: bool,
    }
    let mut unit_linear = Vec::with_capacity(nu);
    let mut n_power = 0usize;
    let mut n_start = 0usize;
    for (g, unit) in s.units.iter().enumerate() {
        let (a, b) = topology.unit_nodes[g];
        let plant_index = topology.unit_plants[g];
        let plant = &s.plants[plant_index];
        let mut row = Vec::with_capacity(nt);
        for t in 0..nt {
            let limits = &operating.units[g][t];
            let total_flow = topology.plant_units[plant_index]
                .iter()
                .map(|&j| {
                    previous.map_or((s.units[j].flow.min + s.units[j].flow.max) / 2., |p| {
                        p.flow[j][t]
                    })
                })
                .sum::<f64>();
            let outlet = previous
                .map_or(initial_head[b], |p| p.head[b][t])
                .max(plant.outlet_head_floor.unwrap_or(f64::NEG_INFINITY));
            let tailwater = plant
                .tailwater_curve
                .as_ref()
                .map_or(0., |c| c.extended_value(total_flow));
            let flow = previous
                .map_or((unit.flow.min + unit.flow.max) / 2., |p| p.flow[g][t])
                .clamp(unit.flow.min, unit.flow.max);
            let head = ((previous.map_or(initial_head[a], |p| p.head[a][t])
                - outlet
                - tailwater
                - unit.loss_factor * flow * flow)
                * unit.mode.power_sign())
            .clamp(unit.head.min, unit.head.max);
            let eta = crate::hydraulics::machine::hydraulic_efficiency(unit, flow, head);
            let coefficient = match unit.mode {
                crate::UnitMode::Pump => 0.00981 * head / (eta * unit.motor_efficiency),
                crate::UnitMode::Generate => {
                    let p_ref = previous_power
                        .as_ref()
                        .map_or((unit.power.min + unit.power.max) / 2., |p| p[g][t])
                        .clamp(unit.power.min, unit.power.max);
                    let electrical = unit
                        .generator_efficiency_curve
                        .as_ref()
                        .map_or(1., |c| c.extended_value(p_ref));
                    0.00981 * head * eta * electrical
                }
            };
            let (uru, urd) =
                crate::operation::equations::unit_power_ramp_active(unit, operating, g, t);
            let (pru, prd) = crate::operation::equations::plant_power_ramp_active(
                topology,
                operating,
                plant_index,
                t,
            );
            let has_power_ramp = uru || urd || pru || prd;
            let need_start = limits.startup_cost != 0.
                || limits.shutdown_cost != 0.
                || limits.startup_gross_head_min.is_some()
                || has_power_ramp;
            if need_start {
                n_start += 1;
            }
            let head_range = problem.unit_head_bounds(g, t);
            let flow_limits = if let crate::Efficiency::Table(table) = &unit.efficiency {
                let table_flow = table.discharge_bounds(head_range);
                crate::Bounds::new(
                    limits.flow.min.max(table_flow.min),
                    limits.flow.max.min(table_flow.max),
                )
            } else {
                limits.flow
            };
            let power_per_discharge = crate::hydraulics::machine::power_per_discharge_bounds(
                unit,
                limits.flow,
                head_range,
            );
            let q_lo = flow_limits.min.max(
                if power_per_discharge.max.is_finite() && power_per_discharge.max > 0. {
                    limits.power.min / power_per_discharge.max
                } else {
                    0.
                },
            );
            let q_hi = flow_limits.max.min(if power_per_discharge.min > 0. {
                limits.power.max / power_per_discharge.min
            } else {
                f64::INFINITY
            });
            let eff_coeff = coefficient.min(power_per_discharge.max);
            let price =
                unit.mode.power_sign() * case.prices[t] * (case.grid[t + 1] - case.grid[t]) / 1000.;
            let need_p =
                unit_needs_power[g] || price < 0. || q_hi * eff_coeff > limits.power.max + 1e-12;
            if need_p {
                n_power += 1;
            }
            row.push(UnitIntervalLinear {
                coefficient,
                flow_limits,
                power_per_discharge,
                q_lo,
                q_hi,
                eff_coeff,
                price,
                need_p,
                need_start,
                has_power_ramp,
            });
        }
        unit_linear.push(row);
    }
    variable!(m, 0. <= start[k in 0..n_start] <= 1.);
    variable!(m, power[k in 0..n_power] >= 0.);
    variable!(m, energy_value[k in 0..n_power]);
    let mut start_cursor = 0;
    let mut power_cursor = 0;
    let mut all_power = Vec::new();
    let mut all_flow = Vec::new();
    let mut all_on = Vec::new();
    let mut all_starts = Vec::new();
    let mut all_stops = Vec::new();
    let mut revenue = zero();
    for (g, unit) in s.units.iter().enumerate() {
        let p_scale = unit.power.max.max(1.);
        let mut powers = Vec::new();
        let mut flows = Vec::new();
        let mut states = Vec::new();
        let mut starts = Vec::new();
        let mut stops = Vec::new();
        for t in 0..nt {
            let limits = &operating.units[g][t];
            if let Some(fixed) = case.commitment.get(&unit.name) {
                m.fix(on[[g, t]], if fixed[t] { 1. } else { 0. })?;
            }
            let info = &unit_linear[g][t];
            let previous_on = if t == 0 {
                zero() + if unit.operation.initial_on { 1. } else { 0. }
            } else {
                on[[g, t - 1]].into()
            };
            let (start_expr, stop_expr) = if info.need_start {
                let start_var = start[[start_cursor]];
                start_cursor += 1;
                if t == 0 {
                    constraint!(
                        m,
                        start_var >= on[[g, t]] - if unit.operation.initial_on { 1. } else { 0. }
                    );
                } else {
                    constraint!(m, start_var >= on[[g, t]] - on[[g, t - 1]]);
                }
                if limits.startup_gross_head_min.is_some()
                    || info.has_power_ramp
                    || limits.startup_cost + limits.shutdown_cost < 0.
                {
                    constraint!(m, start_var <= on[[g, t]]);
                    constraint!(m, start_var <= 1. - previous_on);
                }
                let start_e: Expr<'_> = start_var.into();
                let stop_e = start_e - on[[g, t]] + previous_on;
                (start_e, stop_e)
            } else {
                (zero(), zero())
            };
            if let Some(reference) = &topology.gross_heads[g] {
                let interval_level = |node: usize| {
                    if node < nr {
                        mean_head[t][node]
                    } else {
                        zero() + s.boundaries[node - nr - s.junctions.len()].head
                    }
                };
                let gross = (interval_level(reference.source) - interval_level(reference.target))
                    * unit.mode.power_sign();
                if let Some(lo) = limits.gross_head_min {
                    constraint!(
                        m,
                        gross / 100.
                            >= (lo - (lo - reference.range.min).max(0.) * (1. - on[[g, t]])) / 100.
                    );
                }
                if let Some(hi) = limits.gross_head_max {
                    constraint!(
                        m,
                        gross / 100.
                            <= (hi + (reference.range.max - hi).max(0.) * (1. - on[[g, t]])) / 100.
                    );
                }
                if let Some(lo) = limits.startup_gross_head_min {
                    let vertex_level = |node: usize| {
                        if node < nr {
                            let r = &s.reservoirs[node];
                            let volume = previous.map_or(r.initial_storage, |p| p.storage[node][t]);
                            let d = r.level.mean_data(volume, volume);
                            zero()
                                + d.value
                                + (v[[node, t]] * (r.storage.max - r.storage.min) + r.storage.min
                                    - volume)
                                    * (d.gradient[0] + d.gradient[1])
                        } else {
                            zero() + s.boundaries[node - nr - s.junctions.len()].head
                        }
                    };
                    let initial = (vertex_level(reference.source) - vertex_level(reference.target))
                        * unit.mode.power_sign();
                    constraint!(
                        m,
                        initial / 100.
                            >= (lo - (lo - reference.range.min).max(0.) * (1. - start_expr)) / 100.
                    );
                }
            }
            let q_scaled = q[[g, t]];
            // Score the lower of the reference and bounded power revenues.
            // A poor reference changes the score without ruling out a schedule.
            if info.need_p {
                if info.flow_limits.min > 0. {
                    constraint!(
                        m,
                        q_scaled >= on[[g, t]] * (info.flow_limits.min / flow_scale)
                    );
                }
                constraint!(
                    m,
                    q_scaled <= on[[g, t]] * (info.flow_limits.max / flow_scale)
                );
                let p_scaled = power[[power_cursor]];
                let ev = energy_value[[power_cursor]];
                power_cursor += 1;
                if limits.power.min > 0. {
                    constraint!(m, p_scaled >= on[[g, t]] * (limits.power.min / p_scale));
                }
                constraint!(m, p_scaled <= on[[g, t]] * (limits.power.max / p_scale));
                constraint!(
                    m,
                    p_scaled >= q_scaled * (flow_scale * info.power_per_discharge.min / p_scale)
                );
                if info.power_per_discharge.max.is_finite() {
                    constraint!(
                        m,
                        p_scaled
                            <= q_scaled * (flow_scale * info.power_per_discharge.max / p_scale)
                    );
                }
                constraint!(
                    m,
                    ev <= q_scaled * (flow_scale * info.coefficient * info.price)
                );
                constraint!(m, ev <= p_scaled * (p_scale * info.price));
                powers.push((p_scaled * p_scale).into());
                revenue = revenue + ev * 1000.;
            } else {
                if info.q_lo > 0. {
                    constraint!(m, q_scaled >= on[[g, t]] * (info.q_lo / flow_scale));
                }
                constraint!(m, q_scaled <= on[[g, t]] * (info.q_hi / flow_scale));
                powers.push(zero());
                revenue = revenue + q_scaled * (flow_scale * info.eff_coeff * info.price * 1000.);
            }
            flows.push((q[[g, t]] * flow_scale).into());
            states.push(on[[g, t]].into());
            starts.push(start_expr);
            stops.push(stop_expr);
            if limits.startup_cost != 0. {
                revenue = revenue - start_expr * limits.startup_cost;
            }
            if limits.shutdown_cost != 0. {
                revenue = revenue - stop_expr * limits.shutdown_cost;
            }
        }
        all_power.push(powers);
        all_flow.push(flows);
        all_on.push(states);
        all_starts.push(starts);
        all_stops.push(stops);
    }
    let n_plant_on: usize = topology
        .plant_units
        .iter()
        .enumerate()
        .filter(|&(p, members)| plant_needs_on[p] && members.len() > 1)
        .count()
        * nt;
    variable!(m, plant_on[k in 0..n_plant_on], Bin);
    let mut plant_on_cursor = 0;
    let mut plant_states = Vec::new();
    for (p, members) in topology.plant_units.iter().enumerate() {
        let mut states = Vec::with_capacity(nt);
        if !plant_needs_on[p] {
            states.resize(nt, zero());
        } else if members.len() == 1 {
            for t in 0..nt {
                states.push(on[[members[0], t]].into());
            }
        } else {
            for t in 0..nt {
                let plant_on_var = plant_on[[plant_on_cursor]];
                plant_on_cursor += 1;
                let sum = members.iter().fold(zero(), |sum, &g| sum + on[[g, t]]);
                for &g in members {
                    constraint!(m, plant_on_var >= on[[g, t]]);
                }
                constraint!(m, plant_on_var <= sum);
                states.push(plant_on_var.into());
            }
        }
        plant_states.push(states);
    }
    problem
        .data
        .interlocks
        .constrain(&mut linear_model, &all_on, &gate_on, nt)?;
    if !case.soft_constraints.is_empty() {
        let volumes: Vec<Vec<Expr<'_>>> = s
            .reservoirs
            .iter()
            .enumerate()
            .map(|(r, reservoir)| {
                let range = reservoir.storage.max - reservoir.storage.min;
                (0..=nt)
                    .map(|t| (v[[r, t]] * range + reservoir.storage.min).into())
                    .collect()
            })
            .collect();
        let levels: Vec<Vec<Expr<'_>>> = s
            .reservoirs
            .iter()
            .enumerate()
            .map(|(r, reservoir)| {
                (0..=nt)
                    .map(|t| {
                        let v0 = previous.map_or(reservoir.initial_storage, |p| p.storage[r][t]);
                        let d = reservoir.level.mean_data(v0, v0);
                        (volumes[r][t] - v0) * (d.gradient[0] + d.gradient[1]) + d.value
                    })
                    .collect()
            })
            .collect();
        revenue = revenue
            - problem.data.soft_limits.constrain(
                &mut linear_model,
                &volumes,
                &levels,
                &all_power,
                &all_flow,
            )?;
    }
    let reserve_ids = if problem.data.reserves.groups.is_empty() {
        None
    } else {
        let reserve = crate::reserves::allocate(problem, &mut linear_model, &all_on, None)?;
        crate::reserves::constrain_power(
            problem,
            &mut linear_model,
            &reserve,
            &all_on,
            &plant_states,
            &all_power,
        );
        revenue = revenue + reserve.value;
        Some(reserve.ids())
    };
    crate::operation::equations::constrain(
        &mut linear_model,
        case,
        topology,
        operating,
        &crate::operation::equations::OperatingExpressions {
            power: all_power,
            flow: all_flow,
            on: all_on,
            starts: all_starts,
            stops: all_stops,
            plant_on: plant_states,
        },
    );
    for commitment in excluded {
        let mut difference = zero();
        for g in 0..nu {
            for t in 0..nt {
                difference = if commitment.unit_on[g][t] {
                    difference + 1. - on[[g, t]]
                } else {
                    difference + on[[g, t]]
                };
            }
        }
        for (e, row) in gate_weights.iter().enumerate() {
            for (t, weights) in row.iter().enumerate() {
                if weights.len() > 1 {
                    difference = difference + 1. - weights[commitment.gate_position[e][t]];
                }
            }
        }
        for (k, row) in commitment.river_on.iter().enumerate() {
            for (t, &state) in row.iter().enumerate() {
                difference = difference
                    + if state {
                        1. - river_state[[k, t]]
                    } else {
                        river_state[[k, t]]
                    };
            }
        }
        constraint!(m, difference >= 1.);
    }
    let moving: Vec<_> = s
        .tunnels
        .iter()
        .enumerate()
        .filter_map(|(e, t)| (t.gate_adjustment_cost > 0.).then_some(e))
        .collect();
    variable!(m,0.<=movement[k in 0..moving.len(),t in 0..nt]<=1.);
    for (k, &e) in moving.iter().enumerate() {
        for t in 0..nt {
            let prior = if t == 0 {
                zero() + s.tunnels[e].initial_opening.unwrap_or(s.tunnels[e].opening)
            } else {
                gate_opening[e][t - 1]
            };
            let change = gate_opening[e][t] - prior;
            constraint!(m, movement[[k, t]] >= change);
            constraint!(m, movement[[k, t]] >= -change);
            revenue = revenue - movement[[k, t]] * s.tunnels[e].gate_adjustment_cost;
        }
    }
    revenue = revenue
        + crate::optimization::nlp::linear_expression(&problem.water_value, &river_columns, zero());
    revenue = revenue
        - problem
            .observations
            .cost(&mut linear_model, &river_columns, None)?;
    revenue = revenue - river_transition_cost;
    objective!(m, Max, revenue / 1000.);
    // Proposals solve a linearized hydraulic approximation to seed nonlinear
    // dispatch rather than certify a bound, so fast presolving and a 0.05%
    // relative gap avoid spending seconds proving tiny linearized tails.
    let options = ScipOptions::default()
        .time_limit(Duration::from_secs_f64(seconds))
        .threads(1)
        .presolving(oximo::ScipSetting::Fast)
        .mip_gap(5e-4)
        .verbose(false);
    let result = Scip::new()
        .solve(&m, &options)
        .map_err(|e| Error::Solver(e.to_string()))?;
    let mut proposals = Vec::new();
    for point in &result.solutions {
        let value = |variable| {
            point
                .value_of(variable)
                .map_err(|e| Error::Solver(e.to_string()))?
                .ok_or_else(|| Error::Solver("SCIP returned an incomplete solution".into()))
        };
        let unit_on = (0..nu)
            .map(|g| {
                (0..nt)
                    .map(|t| value(on[[g, t]]).map(|v| v > 0.5))
                    .collect::<Result<Vec<_>, _>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut index = 0;
        let gate_position = operating
            .tunnels
            .iter()
            .map(|row| {
                row.iter()
                    .map(|interval| {
                        if interval.positions.len() == 1 {
                            return Ok(0);
                        }
                        let values = (index..index + interval.positions.len())
                            .map(|j| value(position[[j]]))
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
            .collect::<Result<Vec<_>, _>>()?;
        let river_on = (0..nd)
            .map(|k| {
                (0..nt)
                    .map(|t| value(river_state[[k, t]]).map(|v| v > 0.5))
                    .collect::<Result<Vec<_>, _>>()
            })
            .collect::<Result<Vec<_>, _>>()?;
        let controls = DiscreteControls {
            unit_on,
            gate_position,
            river_on,
        };
        if proposals.iter().any(|p: &Proposal| p.controls == controls) {
            continue;
        }

        let mut storage = vec![vec![0.; nt + 1]; nr];
        let mut flow = vec![vec![0.; nt]; nu];
        let mut tunnel_flow = vec![vec![0.; nt]; s.tunnels.len()];
        let mut river_withdrawal = vec![vec![0.; nt]; s.rivers.len()];
        let mut river_opening = vec![vec![0.; nt]; s.rivers.len()];
        for r in 0..nr {
            for t in 0..=nt {
                let volume = value(v[[r, t]])?;
                storage[r][t] = s.reservoirs[r].storage.min
                    + volume * (s.reservoirs[r].storage.max - s.reservoirs[r].storage.min);
            }
        }
        for g in 0..nu {
            for t in 0..nt {
                flow[g][t] = flow_scale * value(q[[g, t]])?;
            }
        }
        for e in 0..s.tunnels.len() {
            for t in 0..nt {
                tunnel_flow[e][t] = flow_scale * value(qt[[e, t]])?;
            }
        }
        for (k, &r) in routing.outlets.iter().enumerate() {
            for t in 0..nt {
                let withdrawal = flow_scale * value(qr[[k, t]])?;
                river_withdrawal[r][t] = withdrawal;
                river_opening[r][t] = match outlet_gates[k][t] {
                    OutletGate::Fixed(opening) => opening,
                    OutletGate::Scaled { coeff, lo, hi } => {
                        if coeff > 0. {
                            (withdrawal / coeff).clamp(lo, hi)
                        } else {
                            lo
                        }
                    }
                    OutletGate::Var(idx) => value(ga[[idx]])?,
                };
            }
        }
        let junction_head = (nr..nr + s.junctions.len())
            .map(|j| previous.map_or_else(|| vec![initial_head[j]; nt], |p| p.head[j].clone()))
            .collect();
        let mut columns: Vec<_> = flow
            .iter()
            .flatten()
            .copied()
            .chain(tunnel_flow.iter().flatten().copied())
            .chain(
                routing
                    .outlets
                    .iter()
                    .flat_map(|&r| river_withdrawal[r].iter().copied()),
            )
            .collect();
        routing.complete_columns(&mut columns);
        let head = crate::hydraulics::hydraulic_heads(
            case,
            routing,
            &problem.layout,
            &storage,
            &columns,
            junction_head,
        );
        let reserve_capacity = reserve_ids.as_ref().map(|ids| {
            crate::reserves::read_capacity(ids, |id| point.value(id).unwrap_or(f64::NAN))
        });
        proposals.push(Proposal {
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
            reserve_capacity,
        });
        if proposals.len() == maximum {
            break;
        }
    }
    Ok(proposals)
}
