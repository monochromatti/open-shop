//! Numbers of open gates, and stops of plants after a gate closes.
use super::limits::{Measured, ResolvedLimit, intersect};
use crate::{Bounds, Error, ScheduleCase, UnitHistory};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeSet, HashSet},
    ops::Range,
};

/// After any of the tunnels closes, the plants stand still for some hours.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosureWait {
    pub tunnels: Vec<String>,
    pub plants: Vec<String>,
    pub hours: f64,
}
struct OpenCount {
    tunnels: Vec<usize>,
    bounds: Vec<(usize, usize)>,
}
struct ClosurePeriods {
    tunnels: Vec<usize>,
    units: Vec<usize>,
    initial: Range<usize>,
    after_closure: Vec<Range<usize>>,
}
#[derive(Default)]
pub(crate) struct GateInterlocks {
    counts: Vec<OpenCount>,
    waits: Vec<ClosurePeriods>,
    closing_tunnels: Vec<usize>,
    closing_index: Vec<Option<usize>>,
    /// Open before the start. An unknown opening counts as shut, so that no
    /// closure is assumed at the start.
    initial_open: Vec<bool>,
}
impl GateInterlocks {
    pub fn new(
        case: &ScheduleCase,
        topology: &crate::model::Topology,
        limits: &[ResolvedLimit],
    ) -> Result<Self, Error> {
        let s = &case.system;
        let nt = case.intervals();
        let start = case.grid[0];
        let mut data = Self::default();
        let mut closing = BTreeSet::new();
        data.initial_open = s
            .tunnels
            .iter()
            .map(|e| {
                e.gate
                    .as_ref()
                    .is_none_or(|gate| gate.history.last().is_some_and(|b| b > 0.))
            })
            .collect();
        for limit in limits {
            if let Measured::OpenGates(tunnels) = &limit.measured {
                let count = Bounds::new(0., tunnels.len() as f64);
                let bounds = case.grid[..nt]
                    .iter()
                    .map(|&time| {
                        let bounds = intersect(count, limit.bounds(time));
                        let (least, most) = (bounds.min.ceil(), bounds.max.floor());
                        if least > most {
                            return Err(Error::Input(format!(
                                "{}: no number of open gates meets the limit",
                                limit.input.name
                            )));
                        }
                        Ok((least as usize, most as usize))
                    })
                    .collect::<Result<_, _>>()?;
                data.counts.push(OpenCount {
                    tunnels: tunnels.clone(),
                    bounds,
                });
            }
        }
        for wait in &s.closure_waits {
            let invalid = |message: &str| {
                Error::Input(format!(
                    "wait after closing {}: {message}",
                    wait.tunnels.join(", ")
                ))
            };
            {
                if !wait.hours.is_finite()
                    || wait.hours < 0.
                    || !(*case.grid.last().unwrap() + wait.hours).is_finite()
                {
                    return Err(invalid("closure waits must be finite and nonnegative"));
                }
                let mut seen = HashSet::new();
                let members = wait
                    .tunnels
                    .iter()
                    .map(|name| {
                        if !seen.insert(name) {
                            return Err(invalid("repeated tunnel in a closure group"));
                        }
                        let e = s
                            .tunnels
                            .iter()
                            .position(|e| &e.name == name)
                            .ok_or_else(|| invalid("unknown closure tunnel"))?;
                        Ok(e)
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                let mut seen = HashSet::new();
                let mut units = Vec::new();
                for name in &wait.plants {
                    if !seen.insert(name) {
                        return Err(invalid("repeated protected plant"));
                    }
                    let p = s
                        .plants
                        .iter()
                        .position(|p| &p.name == name)
                        .ok_or_else(|| invalid("unknown protected plant"))?;
                    units.extend_from_slice(&topology.plant_units[p]);
                }
                if wait.hours > 0. && (members.is_empty() || units.is_empty()) {
                    return Err(invalid(
                        "a positive closure wait needs tunnels and protected plants",
                    ));
                }
                // Gates that closed before the start and still hold the plants.
                let pending: Vec<f64> = members
                    .iter()
                    .filter_map(|&e| s.tunnels[e].gate.as_ref())
                    .flat_map(|gate| gate.history.stops())
                    .filter(|closed| closed + wait.hours > start)
                    .collect();
                let first = pending.iter().copied().fold(start, f64::min);
                if !pending.is_empty()
                    && units.iter().any(|&g| {
                        let state = UnitHistory::state(&[&s.units[g].history]);
                        state.on || state.hours < start - first
                    })
                {
                    return Err(invalid(
                        "initial protected-unit history does not cover the pending closure wait",
                    ));
                }
                let until = pending
                    .iter()
                    .fold(start, |until, closed| until.max(closed + wait.hours));
                let initial = 0..case.grid[..nt].partition_point(|time| *time < until);
                let after_closure = (0..nt)
                    .map(|t| {
                        t..case.grid[..nt].partition_point(|time| *time - case.grid[t] < wait.hours)
                    })
                    .collect();
                closing.extend(members.iter().copied());
                data.waits.push(ClosurePeriods {
                    tunnels: members,
                    units,
                    initial,
                    after_closure,
                });
            }
        }
        data.closing_tunnels = closing.into_iter().collect();
        // A gate that can move from open to shut within one range has no
        // separate shut state to count.
        let counted = data.counts.iter().flat_map(|rule| &rule.tunnels);
        for &e in counted.chain(&data.closing_tunnels) {
            let gate = s.tunnels[e].gate.as_ref();
            let openings = gate.into_iter().flat_map(|gate| &gate.openings);
            if openings
                .map(|o| o.range())
                .any(|r| r.min == 0. && r.max > 0.)
            {
                return Err(Error::Input(format!(
                    "{}: to count a gate as open or shut, list 0 apart from its range",
                    s.tunnels[e].name
                )));
            }
        }
        data.closing_index = vec![None; s.tunnels.len()];
        for (k, &e) in data.closing_tunnels.iter().enumerate() {
            data.closing_index[e] = Some(k);
        }
        Ok(data)
    }
    pub fn constrain<'a>(
        &self,
        model: &oximo::Model,
        on: &[Vec<oximo::expr::Expr<'a>>],
        open: &[Vec<oximo::expr::Expr<'a>>],
        zero: oximo::expr::Expr<'a>,
        intervals: usize,
    ) {
        use oximo::prelude::*;
        for rule in &self.counts {
            for (t, &(lo, hi)) in rule.bounds.iter().enumerate() {
                let count = rule.tunnels.iter().fold(zero, |sum, &e| sum + open[e][t]);
                constraint!(model, count >= lo as f64);
                constraint!(model, count <= hi as f64);
            }
        }
        variable!(model,0.<=closed[k in 0..self.closing_tunnels.len(),t in 0..intervals]<=1.);
        for (k, &e) in self.closing_tunnels.iter().enumerate() {
            for t in 0..intervals {
                let prior = if t == 0 {
                    zero + if self.initial_open[e] { 1. } else { 0. }
                } else {
                    open[e][t - 1]
                };
                constraint!(model, closed[[k, t]] >= prior - open[e][t]);
                constraint!(model, closed[[k, t]] <= prior);
                constraint!(model, closed[[k, t]] <= 1. - open[e][t]);
            }
        }
        for wait in &self.waits {
            for &g in &wait.units {
                for t in wait.initial.clone() {
                    constraint!(model, on[g][t] == 0.);
                }
                for &e in &wait.tunnels {
                    let k = self.closing_index[e].unwrap();
                    for (t, periods) in wait.after_closure.iter().enumerate() {
                        for p in periods.clone() {
                            constraint!(model, on[g][p] + closed[[k, t]] <= 1.);
                        }
                    }
                }
            }
        }
    }
    pub fn residual(&self, on: &[Vec<bool>], opening: &[Vec<f64>]) -> f64 {
        let mut residual: f64 = 0.;
        for rule in &self.counts {
            for (t, &(lo, hi)) in rule.bounds.iter().enumerate() {
                let count = rule.tunnels.iter().filter(|&&e| opening[e][t] > 0.).count();
                residual = residual.max((lo as f64 - count as f64).max(count as f64 - hi as f64));
            }
        }
        for wait in &self.waits {
            for &g in &wait.units {
                for t in wait.initial.clone() {
                    if on[g][t] {
                        residual = residual.max(1.);
                    }
                }
                for &e in &wait.tunnels {
                    let mut prior = self.initial_open[e];
                    for (t, periods) in wait.after_closure.iter().enumerate() {
                        let current = opening[e][t] > 0.;
                        if prior && !current && periods.clone().any(|p| on[g][p]) {
                            residual = residual.max(1.);
                        }
                        prior = current;
                    }
                }
            }
        }
        residual.max(0.)
    }
}
