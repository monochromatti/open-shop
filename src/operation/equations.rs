//! The same unit and aggregate operating equations for commitment and dispatch.

use crate::{ScheduleCase, model::Topology};
use oximo::prelude::*;

pub(crate) struct OperatingExpressions<'a> {
    /// Electrical power in MW. The commitment model supplies a power variable
    /// enclosed by physical limits. Dispatch supplies power from the exact law.
    pub power: Vec<Vec<Expr<'a>>>,
    pub flow: Vec<Vec<Expr<'a>>>,
    pub on: Vec<Vec<Expr<'a>>>,
    pub starts: Vec<Vec<Expr<'a>>>,
    pub stops: Vec<Vec<Expr<'a>>>,
    pub plant_on: Vec<Vec<Expr<'a>>>,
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

pub(crate) fn constrain(
    m: &Model,
    case: &ScheduleCase,
    topology: &Topology,
    operating: &crate::operation::data::OperatingData,
    variables: &OperatingExpressions<'_>,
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
        let zero = power[g][0] * 0.;
        for row in &topology.unit_commitment[g] {
            let lhs = row
                .coefficients
                .iter()
                .fold(zero, |sum, &(t, a)| sum + on[g][t] * a);
            constraint!(m, lhs >= row.rhs);
        }
        for t in 0..nt {
            let limits = &operating.units[g][t];
            if let Some(fixed) = limits.forced {
                constraint!(m, on[g][t] == if fixed { 1. } else { 0. });
            }
            if let Some(p) = limits.fixed_power {
                constraint!(m, power[g][t] / scale_p == p / scale_p);
            }
            if let Some(q) = limits.fixed_flow {
                constraint!(m, flow[g][t] / scale_q == q / scale_q);
            }
            let (prior_q, prior_q_min, prior_q_max) = if t == 0 {
                match u.operation.previous_flow() {
                    Some(q0) => (Some(zero + q0), q0, q0),
                    None => (None, 0., 0.),
                }
            } else {
                (Some(flow[g][t - 1]), 0., operating.units[g][t - 1].flow.max)
            };
            if let Some(prior) = prior_q {
                let change = (flow[g][t] - prior) / scale_q;
                if let Some(up) = limits.flow_change.up
                    && up < limits.flow.max - prior_q_min - 1e-12
                {
                    constraint!(m, change <= up / scale_q);
                }
                if let Some(down) = limits.flow_change.down
                    && down < prior_q_max - 1e-12
                {
                    constraint!(m, -change <= down / scale_q);
                }
            }
            let (ramp_up, ramp_down) = unit_power_ramp_active(u, operating, g, t);
            if ramp_up || ramp_down {
                let prior = if t == 0 {
                    zero + u.operation.previous_power().unwrap()
                } else {
                    power[g][t - 1]
                };
                let change = (power[g][t] - prior) / scale_p;
                if ramp_up {
                    let up = limits.power_change.up.unwrap();
                    constraint!(
                        m,
                        change <= (up + starts[g][t] * limits.power.min) / scale_p
                    );
                }
                if ramp_down {
                    let down = limits.power_change.down.unwrap();
                    constraint!(
                        m,
                        -change <= (down + stops[g][t] * limits.stopping_power_min) / scale_p
                    );
                }
            }
        }
    }
    for (i, p) in case.system.plants.iter().enumerate() {
        let members = &topology.plant_units[i];
        let zero = power[members[0]][0] * 0.;
        let total_q: Vec<_> = (0..nt)
            .map(|t| members.iter().fold(zero, |sum, &g| sum + flow[g][t]))
            .collect();
        let total_p: Vec<_> = (0..nt)
            .map(|t| members.iter().fold(zero, |sum, &g| sum + power[g][t]))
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
            let lhs = row
                .coefficients
                .iter()
                .fold(zero, |sum, &(t, a)| sum + plant_on[i][t] * a);
            constraint!(m, lhs >= row.rhs);
        }
        for t in 0..nt {
            let limits = &operating.plants[i][t];
            if let Some(fixed) = limits.forced {
                constraint!(m, plant_on[i][t] == if fixed { 1. } else { 0. });
            }
            if let Some(p) = limits.fixed_power {
                constraint!(m, total_p[t] / scale_p == p / scale_p);
            }
            if let Some(q) = limits.fixed_flow {
                constraint!(m, total_q[t] / scale_q == q / scale_q);
            }
            if limits.flow.min > 0. {
                constraint!(
                    m,
                    total_q[t] / scale_q >= plant_on[i][t] * (limits.flow.min / scale_q)
                );
            }
            if limits.power.min > 0. {
                constraint!(
                    m,
                    total_p[t] / scale_p >= plant_on[i][t] * (limits.power.min / scale_p)
                );
            }
            let unit_q_max: f64 = members
                .iter()
                .map(|&g| operating.units[g][t].flow.max)
                .sum();
            if limits.flow.max < unit_q_max - 1e-12 {
                constraint!(m, total_q[t] / scale_q <= limits.flow.max / scale_q);
            }
            let unit_p_max: f64 = members
                .iter()
                .map(|&g| operating.units[g][t].power.max)
                .sum();
            if limits.power.max < unit_p_max - 1e-12 {
                constraint!(m, total_p[t] / scale_p <= limits.power.max / scale_p);
            }

            let curr_q_max = limits.flow.max.min(unit_q_max);
            let (prior_q, prior_q_min, prior_q_max) = if t == 0 {
                match operating.plant_initial_flow[i] {
                    Some(q0) => (Some(zero + q0), q0, q0),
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
                (Some(total_q[t - 1]), 0., prev_max)
            };
            if let Some(prior) = prior_q {
                let change = (total_q[t] - prior) / scale_q;
                if let Some(up) = limits.flow_change.up
                    && up < curr_q_max - prior_q_min - 1e-12
                {
                    constraint!(m, change <= up / scale_q);
                }
                if let Some(down) = limits.flow_change.down
                    && down < prior_q_max - 1e-12
                {
                    constraint!(m, -change <= down / scale_q);
                }
            }
            let (ramp_up, ramp_down) = plant_power_ramp_active(topology, operating, i, t);
            if ramp_up || ramp_down {
                let prior = if t == 0 {
                    zero + operating.plant_initial_power[i].unwrap()
                } else {
                    total_p[t - 1]
                };
                let change = (total_p[t] - prior) / scale_p;
                if ramp_up {
                    let up = limits.power_change.up.unwrap();
                    let jump_up = members.iter().fold(zero, |sum, &g| {
                        sum + starts[g][t] * operating.units[g][t].power.min
                    });
                    constraint!(m, change <= (up + jump_up) / scale_p);
                }
                if ramp_down {
                    let down = limits.power_change.down.unwrap();
                    let jump_down = members.iter().fold(zero, |sum, &g| {
                        sum + stops[g][t] * operating.units[g][t].stopping_power_min
                    });
                    constraint!(m, -change <= (down + jump_down) / scale_p);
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
                        for (&a, &b) in on[g].iter().zip(&on[h]) {
                            constraint!(m, a + b <= 1.);
                        }
                    }
                }
            }
        }
    }
}
