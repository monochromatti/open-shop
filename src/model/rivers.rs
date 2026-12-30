//! Resolve the river network: where each reach starts and ends, and what enters it.

use super::ScheduleCase;
use crate::{Error, RiverTransport, numerics::accuracy::PHYSICAL, river::extrema};
use std::collections::{BTreeMap, HashSet};

/// A river reach between reservoirs, river junctions and boundaries.
pub(crate) struct PreparedRiver {
    /// The reservoir where it starts. None after a river junction.
    pub source: Option<usize>,
    /// The reservoir where it ends. None before a river junction or a boundary.
    pub target: Option<usize>,
    /// Rivers that end in the river junction where this one starts.
    pub upstream: Vec<usize>,
    /// Units whose plant discharges into the river.
    pub units: Vec<usize>,
    /// Tunnels that discharge into the river.
    pub tunnels: Vec<usize>,
}

/// Every river, without the units and tunnels that discharge into it.
pub(super) fn prepare(case: &ScheduleCase) -> Result<Vec<PreparedRiver>, Error> {
    let s = &case.system;
    let reservoir = |name: &str| s.reservoirs.iter().position(|r| r.name == name);
    check_reaches(case)?;
    let mut allocated: BTreeMap<&str, f64> = BTreeMap::new();
    for r in &s.rivers {
        if reservoir(&r.source).is_none() {
            *allocated.entry(&r.source).or_default() += r.allocation;
        } else if r.allocation != 1. {
            return Err(Error::Input(format!(
                "{}: allocation applies only at river junctions",
                r.name
            )));
        }
    }
    for (name, total) in &allocated {
        if (total - 1.).abs() > 1e-12 {
            return Err(Error::Input(format!(
                "{name}: outgoing river allocations must sum to one"
            )));
        }
    }
    for r in &s.rivers {
        if reservoir(&r.target).is_none()
            && !s.boundaries.iter().any(|b| b.name == r.target)
            && !allocated.contains_key(r.target.as_str())
        {
            return Err(Error::Input(format!(
                "{}: river target {} has no outgoing reach",
                r.name, r.target
            )));
        }
    }
    let prepare = |r: &super::River| {
        let source = reservoir(&r.source);
        let joins =
            |(_, other): &(usize, &super::River)| source.is_none() && other.target == r.source;
        PreparedRiver {
            source,
            target: reservoir(&r.target),
            upstream: (s.rivers.iter().enumerate())
                .filter(joins)
                .map(|(i, _)| i)
                .collect(),
            units: vec![],
            tunnels: vec![],
        }
    };
    Ok(s.rivers.iter().map(prepare).collect())
}

/// Check the data of each river by itself.
fn check_reaches(case: &ScheduleCase) -> Result<(), Error> {
    let s = &case.system;
    let (start, end) = (case.grid[0], case.grid[case.grid.len() - 1]);
    let junctions = s.junctions();
    let mut names = HashSet::new();
    for r in &s.rivers {
        if r.name.is_empty()
            || !names.insert(&r.name)
            || r.source.is_empty()
            || r.target.is_empty()
            || r.source == r.target
            || s.reservoirs.iter().any(|n| n.name == r.name)
            || s.boundaries.iter().any(|n| n.name == r.name)
            || [&r.source, &r.target]
                .iter()
                .any(|n| junctions.contains(&n.as_str()))
            || s.boundaries.iter().any(|n| n.name == r.source)
            || !r.capacity.is_finite()
            || r.capacity <= 0.
            || !r.allocation.is_finite()
            || !(0. ..=1.).contains(&r.allocation)
            || !r.water_value.is_finite()
        {
            return Err(Error::Input(format!(
                "{}: invalid river endpoints, capacity, delay or allocation",
                r.name
            )));
        }
        r.transport.validate(r.capacity, end)?;
        // Releases may be negative by the rounding error of their polynomials.
        r.history.validate(&r.name, start)?;
        let tolerance = PHYSICAL * r.capacity.max(1.);
        if (r.history.values.iter()).any(|row| extrema(row).any(|(_, rate)| rate < -tolerance)) {
            return Err(Error::Input(format!(
                "{}: past releases must be nonnegative",
                r.name
            )));
        }
        if let RiverTransport::Distributed { curves } = &r.transport
            && curves.len() > 1
            && r.history
                .values
                .iter()
                .any(|row| row.len() > 1 || row[0] > curves.last().unwrap().reference_flow())
        {
            return Err(Error::Input(format!(
                "{}: a delay that depends on flow needs past releases held within its flow range",
                r.name
            )));
        }
    }
    Ok(())
}

/// The rivers from upstream to downstream. Only a reservoir may close a cycle.
pub(super) fn downstream_order(rivers: &[PreparedRiver]) -> Result<Vec<usize>, Error> {
    let mut order = Vec::new();
    let mut visited = vec![false; rivers.len()];
    while order.len() < rivers.len() {
        let before = order.len();
        for (i, river) in rivers.iter().enumerate() {
            if !visited[i] && river.upstream.iter().all(|&j| visited[j]) {
                order.push(i);
                visited[i] = true;
            }
        }
        if order.len() == before {
            return Err(Error::Input(
                "river cycles require an intervening reservoir".into(),
            ));
        }
    }
    Ok(order)
}
