//! Tunnel gate positions as decisions of the master.
//!
//! ```text
//! w[k] ∈ {0,1}                       position k of one gate and interval, Σ w = 1
//! Q = Σ q[k],  w[k] Q_min(k) ≤ q[k] ≤ w[k] Q_max(k)      share of the discharge
//! loss = Σ loss[k],  loss[k] w[k]² ≥ R(k) |q[k]|³        lost energy flux
//! ```
//!
//! An adjustable gate needs no decision of its own. Its flow is free as long
//! as the loss is at least that of the widest opening, and the opening
//! follows from the resistance `loss / |q|³` it must supply. Openings enter
//! as columns `b` only where their movement `m ≥ |b − b'|` has a price.
//!
//! The loss law is jointly convex in `(w, q, loss)` and exact at an integral
//! position. Its tangents are added by separation (energy.rs).

use super::energy::column;
use crate::numerics::accuracy::PHYSICAL;
use crate::{Bounds, Error, PreparedProblem, optimization::master::Master};
use oximo::prelude::*;

/// One position of a gate in one operating interval.
#[derive(Clone, Copy)]
pub(super) struct Position {
    /// Absent when the gate has no choice.
    pub chosen: Option<VarId>,
    pub range: Bounds,
}

/// Discharge through one open position in one hydraulic step.
#[derive(Clone, Copy)]
pub(super) struct Branch<'m> {
    pub flow: Expr<'m>,
    pub flow_scale: f64,
    /// Lost energy flux, once the network has such a column.
    pub loss: Option<VarId>,
    /// The tunnel's total flow and the energy flux entering with it, above the
    /// elevation given last.
    pub entering: Option<(VarId, VarId, f64)>,
    /// Index of the position in its interval.
    pub position: usize,
    pub chosen: Option<VarId>,
    /// Least resistance over the position's range.
    pub resistance: f64,
    /// Greatest resistance over the position's range, infinite for a passage.
    pub resistance_max: f64,
    /// Discharge this position can carry over the reachable heads, m³/s.
    pub range: Bounds,
}

pub(super) struct Gates<'m> {
    /// Tunnel, operating interval, position.
    pub positions: Vec<Vec<Vec<Position>>>,
    /// Tunnel, hydraulic step, open position.
    pub branches: Vec<Vec<Vec<Branch<'m>>>>,
    pub cost: Expr<'m>,
}

impl<'m> Gates<'m> {
    /// Gates without a choice of position.
    pub fn fixed(problem: &PreparedProblem<'_>, zero: Expr<'m>) -> Self {
        let position = |p: &crate::operation::data::TunnelPosition| Position {
            chosen: None,
            range: Bounds::new(p.opening, p.opening),
        };
        Self {
            positions: problem
                .data
                .operating
                .tunnels
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|cell| cell.positions.iter().map(position).collect())
                        .collect()
                })
                .collect(),
            branches: Vec::new(),
            cost: zero,
        }
    }

    pub fn new(
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        master: &Master<'m>,
        unit_on: &[Vec<Expr<'m>>],
        domains: &[Vec<Bounds>],
    ) -> Result<Self, Error> {
        let case = problem.case();
        let (topology, operating, mesh) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
        );
        let zero = master.zero;
        let scale = master.flow_scale;
        let binary = |used: bool| -> Option<Expr<'m>> {
            used.then(|| {
                let next = model.num_variables();
                variable!(model, gate_position[k in next..=next], Bin);
                gate_position[[next]].into()
            })
        };
        let column = |range: Bounds| column(model, range);
        let id = |e: Expr<'m>| e.var_id().unwrap();
        let mut result = Self {
            positions: Vec::new(),
            branches: Vec::new(),
            cost: zero,
        };
        let mut open_rows = Vec::new();
        for (e, intervals) in operating.tunnels.iter().enumerate() {
            let tunnel = &case.system.tunnels[e];
            let (source, target) = topology.tunnel_nodes[e];
            let mut positions = Vec::new();
            let mut branches = Vec::new();
            let mut open_row = Vec::new();
            let mut previous = tunnel.previous_opening().map(|b| zero + b);
            let price = tunnel.movement_cost();
            for (j, interval) in intervals.iter().enumerate() {
                let choice = interval.positions.len() > 1;
                let lower = if topology.tunnel_outfalls[e].is_some() {
                    0.
                } else {
                    -interval.capacity
                };
                let (mut total, mut open, mut opening) = (zero, zero, zero);
                let mut row = Vec::new();
                let mut choices = Vec::new();
                for gate in &interval.positions {
                    let chosen = binary(choice);
                    let weight = chosen.unwrap_or(zero + 1.);
                    total = total + weight;
                    if gate.opening > 0. {
                        open = open + weight;
                    }
                    if gate.continuous() && price > 0. {
                        let b = column(Bounds::new(gate.range.min.min(0.), gate.range.max))?;
                        constraint!(model, b >= weight * gate.range.min);
                        constraint!(model, b <= weight * gate.range.max);
                        opening = opening + b;
                    } else {
                        opening = opening + weight * gate.opening;
                    }
                    row.push(Position {
                        chosen: chosen.map(id),
                        range: if gate.continuous() {
                            gate.range
                        } else {
                            Bounds::new(gate.opening, gate.opening)
                        },
                    });
                    choices.push((row.len() - 1, gate, chosen));
                }
                if choice {
                    constraint!(model, total == 1.);
                }
                if let Some(previous) = previous.filter(|_| price > 0.) {
                    let movement = column(Bounds::new(0., 1.))?;
                    constraint!(model, movement >= opening - previous);
                    constraint!(model, movement >= previous - opening);
                    result.cost = result.cost + movement * price;
                }
                previous = Some(opening);
                choices.retain(|(_, gate, _)| gate.opening > 0.);
                for t in mesh.cells[j].clone() {
                    let discharge = master.tunnel[[e, t]];
                    let mut sum = zero;
                    let mut step = Vec::new();
                    for (position, gate, chosen) in &choices {
                        let flow = if choices.len() > 1 {
                            column(Bounds::new(
                                lower.min(0.) / scale,
                                interval.capacity / scale,
                            ))?
                        } else {
                            discharge.into()
                        };
                        let discharge_range = |capacity| {
                            let (a, b) = (domains[t][source], domains[t][target]);
                            problem.tunnel_flow_range(e, gate, a, b, capacity)
                        };
                        let rated = Bounds::new(lower, interval.capacity);
                        let range = discharge_range(rated);
                        if let Some(w) = *chosen {
                            // The level difference alone may drive more water
                            // through this position than the tunnel may carry.
                            let free = discharge_range(Bounds::new(-1e12, 1e12));
                            let slack = PHYSICAL * interval.capacity.max(1.);
                            if free.min > rated.max + slack || free.max < rated.min - slack {
                                constraint!(model, w <= 0.);
                            }
                            constraint!(model, flow >= w * (range.min / scale));
                            constraint!(model, flow <= w * (range.max / scale));
                        }
                        if choices.len() == 1 && chosen.is_none() {
                            model.set_bounds(discharge, range.min / scale, range.max / scale)?;
                        }
                        sum = sum + flow;
                        step.push(Branch {
                            flow,
                            loss: None,
                            entering: None,
                            flow_scale: scale,
                            position: *position,
                            chosen: chosen.map(id),
                            resistance: gate.resistance,
                            resistance_max: gate.resistance_max,
                            range,
                        });
                    }
                    if choices.len() > 1 {
                        constraint!(model, sum == discharge);
                    }
                    branches.push(step);
                }
                positions.push(row);
                open_row.push(open);
            }
            result.positions.push(positions);
            result.branches.push(branches);
            open_rows.push(open_row);
        }
        problem
            .data
            .interlocks
            .constrain(model, unit_on, &open_rows, zero, case.intervals());
        Ok(result)
    }
}
