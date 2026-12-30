//! Numbers of open gates, and stops of plants after a gate closes.
use super::{
    breaches::{Breaches, Subject},
    limits::{Measured, ResolvedLimit, intersect},
};
use crate::{Bounds, Error, ScheduleCase, UnitHistory};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet, HashSet},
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
    /// Index of the limit in the case.
    limit: usize,
    tunnels: Vec<usize>,
    bounds: Vec<(usize, usize)>,
}
struct ClosurePeriods {
    tunnels: Vec<usize>,
    units: Vec<usize>,
    initial: Range<usize>,
    after_closure: Vec<Range<usize>>,
}
pub(crate) struct GateInterlocks {
    counts: Vec<OpenCount>,
    waits: Vec<ClosurePeriods>,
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
        let (mut counts, mut waits) = (Vec::new(), Vec::new());
        let initial_open = s
            .tunnels
            .iter()
            .map(|e| {
                e.gate
                    .as_ref()
                    .is_none_or(|gate| gate.history.last().is_some_and(|b| b > 0.))
            })
            .collect();
        for (index, limit) in limits.iter().enumerate() {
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
                counts.push(OpenCount {
                    limit: index,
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
                    units.extend_from_slice(&topology.plants[p].units);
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
                waits.push(ClosurePeriods {
                    tunnels: members,
                    units,
                    initial,
                    after_closure,
                });
            }
        }
        // A gate that can move from open to shut within one range has no
        // separate shut state to count.
        let counted = counts.iter().flat_map(|rule: &OpenCount| &rule.tunnels);
        let closing = waits.iter().flat_map(|wait: &ClosurePeriods| &wait.tunnels);
        for &e in counted.chain(closing) {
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
        Ok(Self {
            counts,
            waits,
            initial_open,
        })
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
        let closing: BTreeSet<usize> = (self.waits.iter())
            .flat_map(|wait| wait.tunnels.iter().copied())
            .collect();
        let row: BTreeMap<usize, usize> = closing.into_iter().zip(0..).collect();
        variable!(model,0.<=closed[k in 0..row.len(),t in 0..intervals]<=1.);
        for (&e, &k) in &row {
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
                    let k = row[&e];
                    for (t, periods) in wait.after_closure.iter().enumerate() {
                        for p in periods.clone() {
                            constraint!(model, on[g][p] + closed[[k, t]] <= 1.);
                        }
                    }
                }
            }
        }
    }
    pub fn residual(
        &self,
        grid: &[f64],
        on: &[Vec<bool>],
        opening: &[Vec<f64>],
        seen: &mut Breaches,
    ) -> f64 {
        let mut residual: f64 = 0.;
        for rule in &self.counts {
            for (t, &(lo, hi)) in rule.bounds.iter().enumerate() {
                let count = rule.tunnels.iter().filter(|&&e| opening[e][t] > 0.).count();
                let (count, range) = (count as f64, Bounds::new(lo as f64, hi as f64));
                let subject = Subject::Limit(rule.limit);
                residual = residual.max(seen.outside(subject, grid[t], count, range, 1.));
            }
        }
        for (k, wait) in self.waits.iter().enumerate() {
            let subject = Subject::ClosureWait(k);
            for &g in &wait.units {
                for t in wait.initial.clone() {
                    if on[g][t] {
                        residual = residual.max(1.);
                        seen.broken(subject, grid[t], 1., Bounds::new(0., 0.));
                    }
                }
                for &e in &wait.tunnels {
                    let mut prior = self.initial_open[e];
                    for (t, periods) in wait.after_closure.iter().enumerate() {
                        let current = opening[e][t] > 0.;
                        if prior
                            && !current
                            && let Some(p) = periods.clone().find(|&p| on[g][p])
                        {
                            residual = residual.max(1.);
                            seen.broken(subject, grid[p], 1., Bounds::new(0., 0.));
                        }
                        prior = current;
                    }
                }
            }
        }
        residual.max(0.)
    }
}
