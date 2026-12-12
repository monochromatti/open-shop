//! Reserve allocation rows and the nonlinear station response equations.

use super::{ReserveCapacity, response_allowance};
use crate::{
    Attribute, Bounds, Error, Object, PreparedProblem,
    numerics::{Affine, LinearForm},
    optimization::{
        constitutive::{Equation, NlpBuilder, PhysicalFunction, Term},
        nlp::LinearModel,
    },
};
use std::sync::Arc;

pub(crate) type CapacityIds<V = usize> = [Vec<Vec<Vec<V>>>; 2];

pub(crate) struct ReserveVariables<E, V> {
    ids: CapacityIds<V>,
    /// Total reserve by direction, unit, operating interval.
    total: [Vec<Vec<E>>; 2],
    pub value: E,
}

impl<E: Clone, V> ReserveVariables<E, V> {
    pub fn total(&self, direction: usize, unit: usize, interval: usize) -> E {
        self.total[direction][unit][interval].clone()
    }

    pub fn ids(self) -> CapacityIds<V> {
        self.ids
    }
}

pub(crate) fn read_capacity<V: Copy>(
    ids: &CapacityIds<V>,
    value: impl Fn(V) -> f64,
) -> ReserveCapacity {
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
                                if (-1e-8..0.).contains(&value) {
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
pub(crate) fn allocate<M: LinearModel>(
    problem: &PreparedProblem<'_>,
    model: &mut M,
    on: &[Vec<M::Expr>],
    initial: Option<&ReserveCapacity>,
) -> Result<ReserveVariables<M::Expr, M::VarId>, Error> {
    let case = problem.case();
    let data = &problem.data.reserves;
    let nc = case.prices.len();
    let nu = case.system.units.len();
    let mut ids = [Vec::new(), Vec::new()];
    let zero = model.zero();
    let mut total = [
        vec![vec![zero.clone(); nc]; nu],
        vec![vec![zero.clone(); nc]; nu],
    ];
    let mut value = zero.clone();
    for (d, ids) in ids.iter_mut().enumerate() {
        let mut qualified = vec![vec![zero.clone(); nc]; nu];
        for (k, group) in data.groups.iter().enumerate() {
            let spec = &case.reserve_groups[k];
            let mut group_ids = Vec::new();
            let mut allocated = vec![zero.clone(); nc];
            for (i, &g) in group.units.iter().enumerate() {
                let mut row = Vec::new();
                for j in 0..nc {
                    let init = initial.map(|cap| [&cap.up, &cap.down][d][k][i][j]);
                    let (id, r) = model.add_var(0., f64::INFINITY, init)?;
                    let bound = case.system.units[g].power.max * f64::from(data.available[g][j]);
                    let mut lhs = r.clone();
                    model.add_scaled(&mut lhs, &on[g][j], -bound);
                    model.constrain_le(lhs, 0.);
                    model.add_scaled(&mut allocated[j], &r, 1.);
                    model.add_scaled(&mut total[d][g][j], &r, 1.);
                    model.add_scaled(&mut qualified[g][j], &r, spec.activation_hours);
                    row.push(id);
                }
                group_ids.push(row);
            }
            ids.push(group_ids);
            for (j, r) in allocated.iter().enumerate() {
                let market = group.market[j][d];
                let max_shortfall = spec.shortfall_cost.map_or(0., |_| market.requirement);
                let init = initial.map(|cap| {
                    let offered: f64 = [&cap.up, &cap.down][d][k].iter().map(|r| r[j]).sum();
                    (market.requirement - offered).clamp(0., max_shortfall)
                });
                let (_, slack) = model.add_var(0., max_shortfall, init)?;
                model.constrain_le(r.clone(), market.maximum);
                let mut lhs = r.clone();
                model.add_scaled(&mut lhs, &slack, 1.);
                model.constrain_ge(lhs, market.requirement);
                let dt = case.grid[j + 1] - case.grid[j];
                model.add_scaled(&mut value, r, market.price * dt);
                model.add_scaled(&mut value, &slack, -(spec.shortfall_cost.unwrap_or(0.) * dt));
            }
        }
        for (g, unit) in case.system.units.iter().enumerate() {
            if let Some(energy) = [unit.reserve.up_energy, unit.reserve.down_energy][d] {
                for used in &qualified[g] {
                    model.constrain_le(used.clone(), energy);
                }
            }
        }
    }
    Ok(ReserveVariables { ids, total, value })
}

/// Power limits on the simultaneous station response. These rows are also
/// valid when the hydraulic conversion equations have been relaxed.
#[allow(clippy::too_many_arguments)]
pub(crate) fn constrain_power<M: LinearModel>(
    problem: &PreparedProblem<'_>,
    model: &mut M,
    reserve: &ReserveVariables<M::Expr, M::VarId>,
    on: &[Vec<M::Expr>],
    plant_on: &[Vec<M::Expr>],
    nominal: &[Vec<M::Expr>],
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
                let mut total = model.zero();
                let mut change = model.zero();
                for &g in members {
                    let unit = &case.system.units[g];
                    let limits = &problem.data.operating.units[g][j];
                    let r = &reserve.total[d][g][j];
                    let mut activated = nominal[g][t].clone();
                    model.add_scaled(&mut activated, r, sign);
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
                    let mut lhs_lo = model.scale(activated.clone(), 1. / scale);
                    model.add_scaled(&mut lhs_lo, &on[g][j], -(minimum / scale));
                    model.constrain_ge(lhs_lo, 0.);

                    let mut lhs_hi = model.scale(activated.clone(), 1. / scale);
                    model.add_scaled(&mut lhs_hi, &on[g][j], -(maximum / scale));
                    model.constrain_le(lhs_hi, 0.);

                    if let Some(max) = response_allowance(
                        case,
                        &Object::Unit(unit.name.clone()),
                        &unit.operation.power_ramp,
                        rates,
                        time,
                        hours,
                        d,
                    ) {
                        model.constrain_le(model.scale(r.clone(), 1. / scale), max / scale);
                    }
                    model.add_scaled(&mut total, &activated, 1.);
                    model.add_scaled(&mut change, r, 1.);
                }
                let scale = members
                    .iter()
                    .map(|&g| case.system.units[g].power.max)
                    .sum::<f64>()
                    .max(1.);
                let mut lhs_lo = model.scale(total.clone(), 1. / scale);
                model.add_scaled(&mut lhs_lo, &plant_on[p][j], -(limits.power.min / scale));
                model.constrain_ge(lhs_lo, 0.);
                model.constrain_le(model.scale(total, 1. / scale), limits.power.max / scale);
                if let Some(max) = response_allowance(
                    case,
                    &object,
                    &plant.operation.power_ramp,
                    rates,
                    time,
                    hours,
                    d,
                ) {
                    model.constrain_le(model.scale(change, 1. / scale), max / scale);
                }
            }
        }
    }
}

/// The same measured conversion law as nominal dispatch, at the aggregate
/// activated tailwater and the scheduled hydraulic node heads.
#[allow(clippy::too_many_arguments)]
pub(crate) fn constrain_hydraulics(
    problem: &PreparedProblem<'_>,
    model: &mut NlpBuilder,
    reserve: &ReserveVariables<Affine, usize>,
    controls: &[Vec<bool>],
    nominal_power: &[Vec<Affine>],
    nominal_flow: &[Vec<Affine>],
    nominal_head: &[Vec<Affine>],
    head: &[Vec<Affine>],
    initial: Option<&crate::optimization::dispatch::DispatchInitial>,
) -> Result<(), Error> {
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
            let plant = &s.plants[problem.data.topology.unit_plants[g]];
            (plant.tailwater_curve.is_some() || s.units[g].loss_factor > 0.).then(|| {
                let index = head_count;
                head_count += layout.plant(problem.data.topology.unit_plants[g]).dt.len();
                index
            })
        })
        .collect();
    let mut tail_count = 0;
    let tail_index: Vec<_> = plants
        .iter()
        .map(|&(p, _)| {
            s.plants[p].tailwater_curve.is_some().then(|| {
                let index = tail_count;
                tail_count += layout.plant(p).dt.len();
                index
            })
        })
        .collect();
    let rq_base = [
        model.add_vars(flow_count, 0., f64::INFINITY).start,
        model.add_vars(flow_count, 0., f64::INFINITY).start,
    ];
    let rh_base = [
        model
            .add_vars(head_count, f64::NEG_INFINITY, f64::INFINITY)
            .start,
        model
            .add_vars(head_count, f64::NEG_INFINITY, f64::INFINITY)
            .start,
    ];
    let rt_base = [
        model
            .add_vars(tail_count, f64::NEG_INFINITY, f64::INFINITY)
            .start,
        model
            .add_vars(tail_count, f64::NEG_INFINITY, f64::INFINITY)
            .start,
    ];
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
        let tail_curve = plant.tailwater_curve.clone().map(Arc::new);
        for (t, &j) in mesh.interval.iter().enumerate() {
            let limits = &problem.data.operating.plants[p][j];
            let running = members.iter().any(|&g| controls[g][j]);
            let time = mesh.grid[t] + mesh.dt[t] / 2.;
            let h_src = &head[source][layout.node(source).cell_at(mesh.grid[t])];
            let h_tgt = &head[target][layout.node(target).cell_at(mesh.grid[t])];
            for d in 0..2 {
                let sign = if d == 0 { 1. } else { -1. };
                let mut total = Affine::zero();
                let mut change = Affine::zero();
                let tail = tail_index[k].map(|i| rt_base[d] + i + t);
                for (i, &g) in members.iter().enumerate() {
                    let a = offset + i;
                    let unit = &s.units[g];
                    let limits = &problem.data.operating.units[g][j];
                    let on = controls[g][j];
                    let scale = unit.flow.max.max(1.);
                    let q = rq_base[d] + flow_index[a] + t;
                    let head_variable = head_index[a].map(|idx| rh_base[d] + idx + t);
                    if !on {
                        model.fix(q, 0.)?;
                        if let Some(h) = head_variable {
                            model.fix(h, 0.)?;
                        }
                        continue;
                    }
                    let flow = Affine::var(q, scale);
                    let mut power = nominal_power[g][t].clone();
                    power.add_scaled(&reserve.total[d][g][j], sign);
                    let mut delta = flow.clone();
                    delta.add_scaled(&nominal_flow[g][t], -1.);
                    let delta = delta.scaled(sign);
                    model.set_bounds(q, limits.flow.min / scale, limits.flow.max / scale)?;
                    let q0 = initial
                        .map_or((limits.flow.min + limits.flow.max) / 2., |start| {
                            start.flow[g][problem.layout.unit_flow(g).cell_at(mesh.grid[t])]
                        })
                        .clamp(limits.flow.min, limits.flow.max);
                    model.set_initial(q, q0 / scale)?;
                    // With no discharge-dependent loss, activation has the
                    // same head as the nominal machine on these node heads.
                    let h: Affine = if let Some(h_var) = head_variable {
                        model.set_bounds(h_var, unit.head.min / 100., unit.head.max / 100.)?;
                        model.set_initial(
                            h_var,
                            (unit.head.min + (unit.head.max - unit.head.min) / 2.) / 100.,
                        )?;
                        // h_var - (h_src - outlet - tail - loss_factor * flow^2) / 100 == 0
                        let mut lin = Affine::var(h_var, 1.);
                        lin.add_scaled(h_src, -1. / 100.);
                        let mut terms = Vec::new();
                        if let Some(floor) = plant.outlet_head_floor {
                            lin.add_const(floor / 100.);
                            let mut depth = h_tgt.clone();
                            depth.add_const(-floor);
                            terms.push(Term {
                                function: PhysicalFunction::PositivePart,
                                inputs: [
                                    depth.into_linear_form(),
                                    Default::default(),
                                    Default::default(),
                                ],
                                weight: 1. / 100.,
                            });
                        } else {
                            lin.add_scaled(h_tgt, 1. / 100.);
                        }
                        if let Some(tv) = tail {
                            lin.add_var(tv, 1.);
                        }
                        if unit.loss_factor != 0. {
                            terms.push(Term {
                                function: PhysicalFunction::Square,
                                inputs: [
                                    LinearForm::variable(q, scale),
                                    Default::default(),
                                    Default::default(),
                                ],
                                weight: unit.loss_factor / 100.,
                            });
                        }
                        if terms.is_empty() {
                            model.add_eq(lin, 0.);
                        } else {
                            model.add_equation(Equation {
                                linear: lin.into_linear_form(),
                                terms,
                                bounds: Bounds::new(0., 0.),
                            });
                        }
                        Affine::var(h_var, 100.)
                    } else {
                        nominal_head[g][t].clone()
                    };
                    model.add_ge(delta.clone().scaled(1. / scale), 0.);
                    if unit.head.min < 0. {
                        model.add_equation(Equation {
                            linear: LinearForm::default(),
                            terms: vec![Term {
                                function: PhysicalFunction::Product,
                                inputs: [
                                    LinearForm::variable(q, 1.),
                                    h.clone().into_linear_form(),
                                    Default::default(),
                                ],
                                weight: 1. / 100.,
                            }],
                            bounds: Bounds::new(0., f64::INFINITY),
                        });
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
                        model.add_le(delta.clone().scaled(1. / scale), max / scale);
                    }
                    model.extend_equations(Equation::production(
                        Arc::clone(&machines[a]),
                        flow.clone().into_linear_form(),
                        h.into_linear_form(),
                        power.into_linear_form(),
                        scale,
                        unit.power.max.max(1.),
                        problem.data.operating.machine_domains[g],
                    ));
                    total.add_scaled(&flow, 1.);
                    change.add_scaled(&delta, 1.);
                }
                let scale = limits
                    .flow
                    .max
                    .min(s.units.iter().map(|u| u.flow.max).sum::<f64>())
                    .max(1.);
                model.add_ge(
                    total.clone().scaled(1. / scale),
                    f64::from(running) * limits.flow.min / scale,
                );
                model.add_le(total.clone().scaled(1. / scale), limits.flow.max / scale);
                if let Some(max) = response_allowance(
                    case,
                    &station,
                    &plant.operation.flow_ramp,
                    rates,
                    time,
                    hours,
                    d,
                ) {
                    model.add_le(change.scaled(1. / scale), max / scale);
                }
                if let (Some(curve), Some(tail)) = (&tail_curve, tail) {
                    let high = *curve.values().last().unwrap();
                    model.set_bounds(tail, curve.values()[0] / 100., high / 100.)?;
                    model.add_equation(Equation {
                        linear: LinearForm::variable(tail, -1.),
                        terms: vec![Term {
                            function: PhysicalFunction::Table(Arc::clone(curve)),
                            inputs: [
                                total.into_linear_form(),
                                Default::default(),
                                Default::default(),
                            ],
                            weight: 1. / 100.,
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
