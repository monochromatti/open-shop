//! Reserve allocation rows and the nonlinear station response equations.

use super::{ReserveCapacity, response_allowance};
use crate::PreparedProblem;
use crate::numerics::accuracy::EQUATION;
use crate::{Attribute, Error, Object};
use oximo::{expr::VarId, prelude::*};

pub(crate) type CapacityIds = [Vec<Vec<Vec<VarId>>>; 2];

pub(crate) struct ReserveVariables<'a> {
    ids: CapacityIds,
    /// Total reserve by direction, unit, operating interval.
    total: [Vec<Vec<Expr<'a>>>; 2],
    pub value: Expr<'a>,
}

impl<'a> ReserveVariables<'a> {
    pub fn total(&self, direction: usize, unit: usize, interval: usize) -> Expr<'a> {
        self.total[direction][unit][interval]
    }

    pub fn columns(&self) -> &CapacityIds {
        &self.ids
    }

    pub fn ids(self) -> CapacityIds {
        self.ids
    }
}

pub(crate) fn read_capacity(ids: &CapacityIds, value: impl Fn(VarId) -> f64) -> ReserveCapacity {
    let read = |d: usize| {
        ids[d]
            .iter()
            .map(|members| {
                members
                    .iter()
                    .map(|row| {
                        row.iter()
                            .map(|id| {
                                let value = value(*id);
                                if (-EQUATION..0.).contains(&value) {
                                    0.
                                } else {
                                    value
                                }
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect()
    };
    ReserveCapacity {
        up: read(0),
        down: read(1),
    }
}

/// Group allocation, response energy and commitment apply to both models.
pub(crate) fn allocate<'a>(
    problem: &PreparedProblem<'_>,
    model: &'a Model,
    on: &[Vec<Expr<'a>>],
    initial: Option<&ReserveCapacity>,
    zero: Expr<'a>,
) -> Result<ReserveVariables<'a>, Error> {
    let case = problem.case();
    let data = &problem.data.reserves;
    let nc = case.prices.len();
    let nu = case.system.units.len();
    let mut ids = [Vec::new(), Vec::new()];
    let mut total = [vec![vec![zero; nc]; nu], vec![vec![zero; nc]; nu]];
    let mut value = zero;
    let members: usize = data.groups.iter().map(|g| g.units.len()).sum();
    variable!(model, capacity[d in 0..2,i in 0..members,j in 0..nc] >= 0.);
    variable!(model, shortfall[d in 0..2,k in 0..data.groups.len(),j in 0..nc] >= 0.);
    for (d, ids) in ids.iter_mut().enumerate() {
        let mut qualified = vec![vec![zero; nc]; nu];
        let mut offset = 0;
        for (k, group) in data.groups.iter().enumerate() {
            let spec = &case.reserve_groups[k];
            let mut group_ids = Vec::new();
            let mut allocated = vec![zero; nc];
            for (i, &g) in group.units.iter().enumerate() {
                let mut row = Vec::new();
                for j in 0..nc {
                    let r = capacity[[d, offset + i, j]];
                    if let Some(initial) = initial {
                        let capacity = [&initial.up, &initial.down][d][k][i][j];
                        model.set_initial(r, capacity)?;
                    }
                    let bound = case.system.units[g].power.max * f64::from(data.available[g][j]);
                    // Implied by the row below. Plans are completed only in a
                    // model where every column has limits.
                    model.set_bounds(r, 0., bound)?;
                    constraint!(model, r <= on[g][j] * bound);
                    allocated[j] = allocated[j] + r;
                    total[d][g][j] = total[d][g][j] + r;
                    qualified[g][j] = qualified[g][j] + r * spec.activation_hours;
                    row.push(r.var_id().unwrap());
                }
                group_ids.push(row);
            }
            offset += group.units.len();
            ids.push(group_ids);
            for (j, &r) in allocated.iter().enumerate() {
                let market = group.market[j][d];
                let slack = shortfall[[d, k, j]];
                let max_shortfall = spec.shortfall_cost.map_or(0., |_| market.requirement);
                model.set_bounds(slack, 0., max_shortfall)?;
                if let Some(initial) = initial {
                    let offered: f64 = [&initial.up, &initial.down][d][k]
                        .iter()
                        .map(|r| r[j])
                        .sum();
                    model.set_initial(
                        slack,
                        (market.requirement - offered).clamp(0., max_shortfall),
                    )?;
                }
                constraint!(model, r <= market.maximum);
                constraint!(model, r + slack >= market.requirement);
                let dt = case.grid[j + 1] - case.grid[j];
                value = value + r * (market.price * dt)
                    - slack * (spec.shortfall_cost.unwrap_or(0.) * dt);
            }
        }
        for (g, unit) in case.system.units.iter().enumerate() {
            if let Some(energy) = [unit.reserve.up_energy, unit.reserve.down_energy][d] {
                for &used in &qualified[g] {
                    constraint!(model, used <= energy);
                }
            }
        }
    }
    Ok(ReserveVariables { ids, total, value })
}

/// Power limits on the simultaneous station response. These rows are also
/// valid when the hydraulic conversion equations have been relaxed.
#[allow(clippy::too_many_arguments)]
pub(crate) fn constrain_power<'a>(
    problem: &PreparedProblem<'_>,
    model: &'a Model,
    reserve: &ReserveVariables<'a>,
    on: &[Vec<Expr<'a>>],
    plant_on: &[Vec<Expr<'a>>],
    nominal: &[Vec<Expr<'a>>],
    zero: Expr<'a>,
) {
    let case = problem.case();
    for (p, members) in problem.data.topology.plant_units.iter().enumerate() {
        let Some(hours) = problem.data.reserves.response_hours[p] else {
            continue;
        };
        let plant = &case.system.plants[p];
        let object = Object::Plant(plant.name.clone());
        let rates = [Attribute::PowerRampUp, Attribute::PowerRampDown];
        let mesh = problem.layout.plant(p);
        for (t, &j) in mesh.interval.iter().enumerate() {
            let time = mesh.grid[t] + mesh.dt[t] / 2.;
            let limits = &problem.data.operating.plants[p][j];
            for d in 0..2 {
                let sign = if d == 0 { 1. } else { -1. };
                let mut total = zero;
                let mut change = zero;
                for &g in members {
                    let unit = &case.system.units[g];
                    let limits = &problem.data.operating.units[g][j];
                    let r = reserve.total[d][g][j];
                    let margin = on[g][j] * limits.reserve_margin[d];
                    let activated = nominal[g][t] + (r + margin) * sign;
                    let conversion = crate::hydraulics::machine::power_per_discharge_bounds(
                        unit,
                        limits.flow,
                        problem.unit_head_bounds(g, j),
                    );
                    let minimum = limits.power.min.max(conversion.min * limits.flow.min);
                    let maximum = if conversion.max.is_finite() {
                        limits.power.max.min(conversion.max * limits.flow.max)
                    } else {
                        limits.power.max
                    };
                    let scale = unit.power.max.max(1.);
                    constraint!(model, activated / scale >= on[g][j] * (minimum / scale));
                    constraint!(model, activated / scale <= on[g][j] * (maximum / scale));
                    if let Some(max) = response_allowance(
                        case,
                        &Object::Unit(unit.name.clone()),
                        &unit.operation.power_ramp,
                        rates,
                        time,
                        hours,
                        d,
                    ) {
                        constraint!(model, r / scale <= max / scale);
                    }
                    total = total + activated;
                    change = change + r;
                }
                let scale = members
                    .iter()
                    .map(|&g| case.system.units[g].power.max)
                    .sum::<f64>()
                    .max(1.);
                constraint!(
                    model,
                    total / scale >= plant_on[p][j] * (limits.power.min / scale)
                );
                constraint!(model, total / scale <= limits.power.max / scale);
                if let Some(max) = response_allowance(
                    case,
                    &object,
                    &plant.operation.power_ramp,
                    rates,
                    time,
                    hours,
                    d,
                ) {
                    constraint!(model, change / scale <= max / scale);
                }
            }
        }
    }
}

/// The same measured conversion law as nominal dispatch, at the aggregate
/// activated tailwater and the scheduled hydraulic node heads.
#[allow(clippy::too_many_arguments)]
pub(crate) fn constrain_hydraulics<'a>(
    problem: &PreparedProblem<'_>,
    model: &'a Model,
    reserve: &ReserveVariables<'a>,
    controls: &[Vec<bool>],
    nominal_power: &[Vec<Expr<'a>>],
    nominal_flow: &[Vec<Expr<'a>>],
    nominal_head: &[Vec<Expr<'a>>],
    head: &[Vec<Expr<'a>>],
    initial: Option<&crate::optimization::dispatch::DispatchInitial>,
    laws: &mut Vec<crate::optimization::constitutive::Equation>,
    zero: Expr<'a>,
) -> Result<(), Error> {
    use crate::{
        Bounds,
        optimization::constitutive::{Equation, PhysicalFunction, Term},
        optimization::nlp::linear_form,
    };
    use std::sync::Arc;
    let case = problem.case();
    let s = &case.system;
    let layout = &problem.layout;
    let plants: Vec<_> = problem
        .data
        .reserves
        .response_hours
        .iter()
        .enumerate()
        .filter_map(|(p, &h)| h.map(|h| (p, h)))
        .collect();
    let units: Vec<_> = plants
        .iter()
        .flat_map(|&(p, _)| problem.data.topology.plant_units[p].iter().copied())
        .collect();
    let mut flow_count = 0;
    let flow_index: Vec<_> = units
        .iter()
        .map(|&g| {
            let k = flow_count;
            flow_count += layout.plant(problem.data.topology.unit_plants[g]).dt.len();
            k
        })
        .collect();
    let mut head_count = 0;
    let head_index: Vec<_> = units
        .iter()
        .map(|&g| {
            let p = problem.data.topology.unit_plants[g];
            (problem.data.topology.tailwater[p].is_some() || s.units[g].loss_factor > 0.).then(
                || {
                    let index = head_count;
                    head_count += layout.plant(problem.data.topology.unit_plants[g]).dt.len();
                    index
                },
            )
        })
        .collect();
    let mut tail_count = 0;
    let tail_index: Vec<_> = plants
        .iter()
        .map(|&(p, _)| {
            problem.data.topology.tailwater[p].is_some().then(|| {
                let index = tail_count;
                tail_count += layout.plant(p).dt.len();
                index
            })
        })
        .collect();
    variable!(model,reserve_q[d in 0..2,k in 0..flow_count]>=0.);
    variable!(model,reserve_head[d in 0..2,k in 0..head_count]);
    variable!(model,reserve_tail[d in 0..2,k in 0..tail_count]);
    let machines: Vec<_> = units
        .iter()
        .map(|&g| Arc::new(s.units[g].clone()))
        .collect();
    let rates = [Attribute::FlowRampUp, Attribute::FlowRampDown];
    let mut offset = 0;
    for (k, &(p, hours)) in plants.iter().enumerate() {
        let mesh = layout.plant(p);
        let plant = &s.plants[p];
        let station = Object::Plant(plant.name.clone());
        let members = &problem.data.topology.plant_units[p];
        let (source, target) = problem.data.topology.unit_nodes[members[0]];
        let tail_curve = problem.data.topology.tailwater[p].clone();
        for (t, &j) in mesh.interval.iter().enumerate() {
            let limits = &problem.data.operating.plants[p][j];
            let running = members.iter().any(|&g| controls[g][j]);
            let time = mesh.grid[t] + mesh.dt[t] / 2.;
            let outlet = plant.outlet_head_floor.map_or(
                head[target][layout.node(target).cell_at(mesh.grid[t])],
                |floor| {
                    (head[target][layout.node(target).cell_at(mesh.grid[t])]
                        + floor
                        + (head[target][layout.node(target).cell_at(mesh.grid[t])] - floor).abs())
                        * 0.5
                },
            );
            let gross = head[source][layout.node(source).cell_at(mesh.grid[t])] - outlet;
            for d in 0..2 {
                let sign = if d == 0 { 1. } else { -1. };
                let mut total = zero;
                let mut change = zero;
                let tail = tail_index[k].map(|i| reserve_tail[[d, i + t]]);
                for (i, &g) in members.iter().enumerate() {
                    let a = offset + i;
                    let unit = &s.units[g];
                    let limits = &problem.data.operating.units[g][j];
                    let on = controls[g][j];
                    let scale = unit.flow.max.max(1.);
                    let q = reserve_q[[d, flow_index[a] + t]];
                    let head_variable = head_index[a].map(|i| reserve_head[[d, i + t]]);
                    if !on {
                        model.fix(q, 0.)?;
                        if let Some(h) = head_variable {
                            model.fix(h, 0.)?;
                        }
                        continue;
                    }
                    let flow: Expr<'_> = (q * scale).into();
                    let activated = reserve.total[d][g][j] + limits.reserve_margin[d];
                    let power = nominal_power[g][t] + activated * sign;
                    let delta = (flow - nominal_flow[g][t]) * sign;
                    model.set_bounds(q, limits.flow.min / scale, limits.flow.max / scale)?;
                    let q0 = initial
                        .map_or((limits.flow.min + limits.flow.max) / 2., |start| {
                            start.flow[g][problem.layout.unit_flow(g).cell_at(mesh.grid[t])]
                        })
                        .clamp(limits.flow.min, limits.flow.max);
                    model.set_initial(q, q0 / scale)?;
                    // With no discharge-dependent loss, activation has the
                    // same head as the nominal machine on these node heads.
                    let h: Expr<'_> = if let Some(h) = head_variable {
                        let tail = tail.map_or(zero, |v| v.into());
                        let net = gross - tail - flow.square() * unit.loss_factor;
                        model.set_bounds(h, unit.head.min, unit.head.max)?;
                        model
                            .set_initial(h, unit.head.min + (unit.head.max - unit.head.min) / 2.)?;
                        constraint!(model, h == net);
                        h.into()
                    } else {
                        nominal_head[g][t]
                    };
                    constraint!(model, delta / scale >= 0.);
                    if unit.head.min < 0. {
                        constraint!(model, q * h >= 0.);
                    }
                    if let Some(max) = response_allowance(
                        case,
                        &Object::Unit(unit.name.clone()),
                        &unit.operation.flow_ramp,
                        rates,
                        time,
                        hours,
                        d,
                    ) {
                        constraint!(model, delta / scale <= max / scale);
                    }
                    laws.extend(Equation::production(
                        Arc::clone(&machines[a]),
                        linear_form(model, flow)?,
                        linear_form(model, h)?,
                        linear_form(model, power)?,
                        scale,
                        unit.power.max.max(1.),
                        problem.data.operating.machine_domains[g],
                    ));
                    total = total + flow;
                    change = change + delta;
                }
                let scale = limits
                    .flow
                    .max
                    .min(s.units.iter().map(|u| u.flow.max).sum::<f64>())
                    .max(1.);
                constraint!(
                    model,
                    total / scale >= f64::from(running) * limits.flow.min / scale
                );
                constraint!(model, total / scale <= limits.flow.max / scale);
                if let Some(max) = response_allowance(
                    case,
                    &station,
                    &plant.operation.flow_ramp,
                    rates,
                    time,
                    hours,
                    d,
                ) {
                    constraint!(model, change / scale <= max / scale);
                }
                if let (Some(curve), Some(tail)) = (&tail_curve, tail) {
                    // Activation changes the aggregate discharge, not the
                    // scheduled receiving level.
                    let range = curve.range(0., limits.flow.max);
                    model.set_bounds(tail, range.min, range.max)?;
                    let receiving = head[target][layout.node(target).cell_at(mesh.grid[t])];
                    laws.push(Equation {
                        linear: linear_form(model, (-tail).into())?,
                        terms: vec![Term {
                            function: PhysicalFunction::LevelFlow(Arc::clone(curve)),
                            inputs: [
                                linear_form(model, total)?,
                                linear_form(model, receiving)?,
                                Default::default(),
                            ],
                            weight: 1.,
                        }],
                        bounds: Bounds::new(0., 0.),
                    });
                }
            }
        }
        offset += members.len();
    }
    Ok(())
}
