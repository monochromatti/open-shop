//! The same unit and aggregate operating equations for commitment and dispatch.

use super::{
    States,
    data::{OperatingData, OutputInterval},
    history::Previous,
    limits::Part,
};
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

/// Hold every state for its least time.
pub(crate) fn hold_states<'a>(m: &Model, states: &States, on: &[Expr<'a>], zero: Expr<'a>) {
    for row in &states.least_times {
        let terms = row.coefficients.iter();
        let lhs = terms.fold(zero, |sum, &(t, a)| sum + on[t] * a);
        constraint!(m, lhs >= row.rhs);
    }
}

pub(crate) fn constrain(
    m: &Model,
    case: &ScheduleCase,
    topology: &Topology,
    operating: &OperatingData,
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
    for output in operating.outputs(topology) {
        let members = &output.members;
        let zero = power[members[0]][0] * 0.;
        let total =
            |rows: &[Vec<_>], t: usize| members.iter().fold(zero, |sum, &g| sum + rows[g][t]);
        let [scale_q, scale_p] = output.scales(&case.system.units);
        let running = match output.part {
            Part::Plant(p) => &plant_on[p],
            _ => &on[members[0]],
        };
        hold_states(m, output.states, running, zero);
        for (t, limits) in output.intervals.iter().enumerate() {
            let (q, p) = (total(flow, t), total(power, t));
            if let Some(fixed) = limits.forced {
                constraint!(m, running[t] == if fixed { 1. } else { 0. });
            }
            if let Some(fixed) = limits.fixed_power {
                constraint!(m, p / scale_p == fixed / scale_p);
            }
            if let Some(fixed) = limits.fixed_flow {
                constraint!(m, q / scale_q == fixed / scale_q);
            }
            // The machine equations keep a unit in its range at every step.
            if let Part::Plant(_) = output.part {
                constraint!(m, q / scale_q >= running[t] * (limits.flow.min / scale_q));
                constraint!(m, p / scale_p >= running[t] * (limits.power.min / scale_p));
                constraint!(m, q / scale_q <= limits.flow.max / scale_q);
                constraint!(m, p / scale_p <= limits.power.max / scale_p);
            }

            let before = |rows: &[Vec<_>], previous: Option<Previous>| match t {
                0 => previous.map(|value| zero + value.mean),
                _ => Some(total(rows, t - 1)),
            };
            if let Some(prior) = before(flow, output.previous.flow) {
                let change = (q - prior) / scale_q;
                if let Some(up) = limits.flow_change.up {
                    constraint!(m, change <= up / scale_q);
                }
                if let Some(down) = limits.flow_change.down {
                    constraint!(m, -change <= down / scale_q);
                }
            }
            // Nonnegative power and the two interval upper bounds already
            // imply any looser ramp, even before the nonnegative allowance
            // for starting or stopping units.
            if let Some(prior) = before(power, output.previous.power) {
                let previous_max = match t {
                    0 => output.previous.power.unwrap().mean,
                    _ => output.intervals[t - 1].power.max,
                };
                let change = (p - prior) / scale_p;
                let jump = |moves: &[Vec<_>], least: fn(&OutputInterval) -> f64| {
                    members.iter().fold(zero, |sum, &g| {
                        sum + moves[g][t] * least(&operating.units[g][t])
                    })
                };
                if let Some(up) = limits.power_change.up.filter(|&v| v < limits.power.max) {
                    let allowance = jump(starts, |unit| unit.power.min);
                    constraint!(m, change <= (up + allowance) / scale_p);
                }
                if let Some(down) = limits.power_change.down.filter(|&v| v < previous_max) {
                    let allowance = jump(stops, |unit| unit.stopping_power_min);
                    constraint!(m, -change <= (down + allowance) / scale_p);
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
