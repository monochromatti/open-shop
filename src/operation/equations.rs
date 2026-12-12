//! The same unit and aggregate operating equations for commitment and dispatch.

use crate::{ScheduleCase, model::Topology, optimization::nlp::LinearModel};

pub(crate) struct OperatingExpressions<E> {
    /// Electrical power in MW. The commitment model supplies a power variable
    /// enclosed by physical limits. Dispatch supplies power from the exact law.
    pub power: Vec<Vec<E>>,
    pub flow: Vec<Vec<E>>,
    pub on: Vec<Vec<E>>,
    pub starts: Vec<Vec<E>>,
    pub stops: Vec<Vec<E>>,
    pub plant_on: Vec<Vec<E>>,
}

pub(crate) fn unit_power_ramp_active(
    unit: &crate::Unit,
    operating: &crate::operation::data::OperatingData,
    g: usize,
    t: usize,
) -> (bool, bool) {
    let limits = &operating.units[g][t];
    let (prior_min, prior_max) = if t == 0 {
        let Some(p0) = unit.operation.previous_power() else {
            return (false, false);
        };
        (p0, p0)
    } else {
        (0., operating.units[g][t - 1].power.max)
    };
    let up = limits
        .power_change
        .up
        .is_some_and(|up| up < limits.power.max - prior_min - 1e-12);
    let down = limits
        .power_change
        .down
        .is_some_and(|down| down < prior_max - 1e-12);
    (up, down)
}

pub(crate) fn plant_power_ramp_active(
    topology: &Topology,
    operating: &crate::operation::data::OperatingData,
    p: usize,
    t: usize,
) -> (bool, bool) {
    let members = &topology.plant_units[p];
    let limits = &operating.plants[p][t];
    let curr_max = limits.power.max.min(
        members
            .iter()
            .map(|&g| operating.units[g][t].power.max)
            .sum(),
    );
    let (prior_min, prior_max) = if t == 0 {
        let Some(p0) = operating.plant_initial_power[p] else {
            return (false, false);
        };
        (p0, p0)
    } else {
        let prev = &operating.plants[p][t - 1];
        let prev_max = prev.power.max.min(
            members
                .iter()
                .map(|&g| operating.units[g][t - 1].power.max)
                .sum(),
        );
        (0., prev_max)
    };
    let up = limits
        .power_change
        .up
        .is_some_and(|up| up < curr_max - prior_min - 1e-12);
    let down = limits
        .power_change
        .down
        .is_some_and(|down| down < prior_max - 1e-12);
    (up, down)
}

pub(crate) fn constrain<M: LinearModel>(
    m: &mut M,
    case: &ScheduleCase,
    topology: &Topology,
    operating: &crate::operation::data::OperatingData,
    variables: &OperatingExpressions<M::Expr>,
) {
    let OperatingExpressions {
        power,
        flow,
        on,
        starts,
        stops,
        plant_on,
    } = variables;
    let nt = case.prices.len();
    for (g, u) in case.system.units.iter().enumerate() {
        let scale_q = u.flow.max.max(1.);
        let scale_p = u.power.max.max(1.);
        for row in &topology.unit_commitment[g] {
            let mut lhs = m.zero();
            for &(t, a) in &row.coefficients {
                m.add_scaled(&mut lhs, &on[g][t], a);
            }
            m.constrain_ge(lhs, row.rhs);
        }
        for t in 0..nt {
            let limits = &operating.units[g][t];
            if let Some(fixed) = limits.forced {
                m.constrain_eq(on[g][t].clone(), if fixed { 1. } else { 0. });
            }
            if let Some(p) = limits.fixed_power {
                m.constrain_eq(m.scale(power[g][t].clone(), 1. / scale_p), p / scale_p);
            }
            if let Some(q) = limits.fixed_flow {
                m.constrain_eq(m.scale(flow[g][t].clone(), 1. / scale_q), q / scale_q);
            }
            let (prior_q, prior_q_min, prior_q_max) = if t == 0 {
                match u.operation.previous_flow() {
                    Some(q0) => (Some(m.constant(q0)), q0, q0),
                    None => (None, 0., 0.),
                }
            } else {
                (
                    Some(flow[g][t - 1].clone()),
                    0.,
                    operating.units[g][t - 1].flow.max,
                )
            };
            if let Some(prior) = prior_q {
                let mut change = m.scale(flow[g][t].clone(), 1. / scale_q);
                m.add_scaled(&mut change, &prior, -1. / scale_q);
                if let Some(up) = limits.flow_change.up
                    && up < limits.flow.max - prior_q_min - 1e-12
                {
                    m.constrain_le(change.clone(), up / scale_q);
                }
                if let Some(down) = limits.flow_change.down
                    && down < prior_q_max - 1e-12
                {
                    m.constrain_le(m.scale(change, -1.), down / scale_q);
                }
            }
            let (ramp_up, ramp_down) = unit_power_ramp_active(u, operating, g, t);
            if ramp_up || ramp_down {
                let prior = if t == 0 {
                    m.constant(u.operation.previous_power().unwrap())
                } else {
                    power[g][t - 1].clone()
                };
                let mut change = m.scale(power[g][t].clone(), 1. / scale_p);
                m.add_scaled(&mut change, &prior, -1. / scale_p);
                if ramp_up {
                    let up = limits.power_change.up.unwrap();
                    let mut lhs = change.clone();
                    m.add_scaled(&mut lhs, &starts[g][t], -limits.power.min / scale_p);
                    m.constrain_le(lhs, up / scale_p);
                }
                if ramp_down {
                    let down = limits.power_change.down.unwrap();
                    let mut lhs = m.scale(change, -1.);
                    m.add_scaled(&mut lhs, &stops[g][t], -limits.stopping_power_min / scale_p);
                    m.constrain_le(lhs, down / scale_p);
                }
            }
        }
    }
    for (i, p) in case.system.plants.iter().enumerate() {
        let members = &topology.plant_units[i];
        let total_q: Vec<_> = (0..nt)
            .map(|t| {
                let mut sum = m.zero();
                for &g in members {
                    m.add_scaled(&mut sum, &flow[g][t], 1.);
                }
                sum
            })
            .collect();
        let total_p: Vec<_> = (0..nt)
            .map(|t| {
                let mut sum = m.zero();
                for &g in members {
                    m.add_scaled(&mut sum, &power[g][t], 1.);
                }
                sum
            })
            .collect();
        let scale_q = p
            .flow_max
            .unwrap_or_else(|| members.iter().map(|&g| case.system.units[g].flow.max).sum())
            .max(1.);
        let scale_p = p
            .power_max
            .unwrap_or_else(|| {
                members
                    .iter()
                    .map(|&g| case.system.units[g].power.max)
                    .sum()
            })
            .max(1.);
        for row in &topology.plant_commitment[i] {
            let mut lhs = m.zero();
            for &(t, a) in &row.coefficients {
                m.add_scaled(&mut lhs, &plant_on[i][t], a);
            }
            m.constrain_ge(lhs, row.rhs);
        }
        for t in 0..nt {
            let limits = &operating.plants[i][t];
            if let Some(fixed) = limits.forced {
                m.constrain_eq(plant_on[i][t].clone(), if fixed { 1. } else { 0. });
            }
            if let Some(p) = limits.fixed_power {
                m.constrain_eq(m.scale(total_p[t].clone(), 1. / scale_p), p / scale_p);
            }
            if let Some(q) = limits.fixed_flow {
                m.constrain_eq(m.scale(total_q[t].clone(), 1. / scale_q), q / scale_q);
            }
            if limits.flow.min > 0. {
                let mut lhs = m.scale(total_q[t].clone(), 1. / scale_q);
                m.add_scaled(&mut lhs, &plant_on[i][t], -(limits.flow.min / scale_q));
                m.constrain_ge(lhs, 0.);
            }
            if limits.power.min > 0. {
                let mut lhs = m.scale(total_p[t].clone(), 1. / scale_p);
                m.add_scaled(&mut lhs, &plant_on[i][t], -(limits.power.min / scale_p));
                m.constrain_ge(lhs, 0.);
            }
            let unit_q_max: f64 = members.iter().map(|&g| operating.units[g][t].flow.max).sum();
            if limits.flow.max < unit_q_max - 1e-12 {
                m.constrain_le(
                    m.scale(total_q[t].clone(), 1. / scale_q),
                    limits.flow.max / scale_q,
                );
            }
            let unit_p_max: f64 = members
                .iter()
                .map(|&g| operating.units[g][t].power.max)
                .sum();
            if limits.power.max < unit_p_max - 1e-12 {
                m.constrain_le(
                    m.scale(total_p[t].clone(), 1. / scale_p),
                    limits.power.max / scale_p,
                );
            }

            let curr_q_max = limits.flow.max.min(unit_q_max);
            let (prior_q, prior_q_min, prior_q_max) = if t == 0 {
                match operating.plant_initial_flow[i] {
                    Some(q0) => (Some(m.constant(q0)), q0, q0),
                    None => (None, 0., 0.),
                }
            } else {
                let prev = &operating.plants[i][t - 1];
                let prev_max = prev.flow.max.min(
                    members
                        .iter()
                        .map(|&g| operating.units[g][t - 1].flow.max)
                        .sum(),
                );
                (Some(total_q[t - 1].clone()), 0., prev_max)
            };
            if let Some(prior) = prior_q {
                let mut change = m.scale(total_q[t].clone(), 1. / scale_q);
                m.add_scaled(&mut change, &prior, -1. / scale_q);
                if let Some(up) = limits.flow_change.up
                    && up < curr_q_max - prior_q_min - 1e-12
                {
                    m.constrain_le(change.clone(), up / scale_q);
                }
                if let Some(down) = limits.flow_change.down
                    && down < prior_q_max - 1e-12
                {
                    m.constrain_le(m.scale(change, -1.), down / scale_q);
                }
            }
            let (ramp_up, ramp_down) = plant_power_ramp_active(topology, operating, i, t);
            if ramp_up || ramp_down {
                let prior = if t == 0 {
                    m.constant(operating.plant_initial_power[i].unwrap())
                } else {
                    total_p[t - 1].clone()
                };
                let mut change = m.scale(total_p[t].clone(), 1. / scale_p);
                m.add_scaled(&mut change, &prior, -1. / scale_p);
                if ramp_up {
                    let up = limits.power_change.up.unwrap();
                    let mut lhs = change.clone();
                    for &g in members {
                        m.add_scaled(
                            &mut lhs,
                            &starts[g][t],
                            -operating.units[g][t].power.min / scale_p,
                        );
                    }
                    m.constrain_le(lhs, up / scale_p);
                }
                if ramp_down {
                    let down = limits.power_change.down.unwrap();
                    let mut lhs = m.scale(change, -1.);
                    for &g in members {
                        m.add_scaled(
                            &mut lhs,
                            &stops[g][t],
                            -operating.units[g][t].stopping_power_min / scale_p,
                        );
                    }
                    m.constrain_le(lhs, down / scale_p);
                }
            }
        }
    }
    // Each group's maximum on-state plus every competing group's maximum is <=1.
    // Pairwise rows avoid adding an integer variable for a derived mode indicator.
    for rule in &topology.exclusions {
        for (i, a) in rule.iter().enumerate() {
            for b in &rule[..i] {
                for &g in a {
                    for &h in b {
                        for (a, b) in on[g].iter().zip(&on[h]) {
                            let mut lhs = a.clone();
                            m.add_scaled(&mut lhs, b, 1.);
                            m.constrain_le(lhs, 1.);
                        }
                    }
                }
            }
        }
    }
}
