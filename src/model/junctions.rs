//! Points where tunnels and plants meet without storing water.
//!
//! A junction is no input of its own. It is any end of a tunnel or plant that
//! names neither a reservoir, a boundary nor a river. Its flows sum to zero.
//!
//! The network bounds its head `H`. Water loses energy along a tunnel and in a
//! turbine, and a pump adds at most its greatest head `h⁺`. Water that arrives at
//! a junction, followed upstream, started from a reservoir or boundary, and water
//! that leaves ends in one. For flow from `a` to `b`,
//!
//! ```text
//!   H_b ≤ H_a         through a tunnel or turbine,
//!   H_b ≤ H_a + h⁺    through a pump.
//! ```
//!
//! `H` lies between the least of its lower and the greatest of its upper bounds,
//! since we do not know which way the water goes. Without flow, open tunnels
//! equate the heads. A closed or dry connection leaves `H` undetermined, and a
//! head in the range is then chosen. If a tunnel without a gate loses `R Q|Q|`,
//! its capacity `C` also gives `|H_a − H_b| ≤ R C²`.

use super::{HydroSystem, ScheduleCase, Topology};
use crate::model::PreparedTunnel;
use crate::{
    Bounds, Error, UnitMode,
    hydraulics::passage::LossLaw,
    operation::limits::{intersect, level_range},
};
use std::collections::HashSet;

impl HydroSystem {
    /// Names of the junctions: ends of tunnels and plants that are neither
    /// reservoirs, boundaries nor rivers, in the order of first mention. Heads
    /// in a schedule follow the reservoirs, these junctions and the boundaries.
    pub fn junctions(&self) -> Vec<&str> {
        let reservoirs = self.reservoirs.iter().map(|r| r.name.as_str());
        let boundaries = self.boundaries.iter().map(|b| b.name.as_str());
        let rivers = self.rivers.iter().map(|r| r.name.as_str());
        let mut known: HashSet<_> = reservoirs.chain(boundaries).chain(rivers).collect();
        self.ends().filter(|name| known.insert(name)).collect()
    }
    /// Both ends of every tunnel, then of every plant.
    pub(super) fn ends(&self) -> impl Iterator<Item = &str> {
        let tunnels = self.tunnels.iter().map(|t| [&t.source, &t.target]);
        let plants = self.plants.iter().map(|p| [&p.source, &p.target]);
        tunnels.chain(plants).flatten().map(String::as_str)
    }
}

/// Head that each reservoir, junction and boundary can have, m. `limit` states
/// the range that the limits leave to a junction.
pub(crate) fn head_ranges(
    case: &ScheduleCase,
    topology: &Topology,
    limit: impl Fn(usize) -> Bounds,
) -> Result<Vec<Bounds>, Error> {
    let s = &case.system;
    let junctions = topology.nodes.junctions();
    let mut head: Vec<_> = (0..topology.nodes.len())
        .map(|n| match junctions.contains(&n) {
            true => Bounds::new(f64::INFINITY, f64::NEG_INFINITY),
            false => level_range(case, topology.nodes, n),
        })
        .collect();
    // Least drop of the head from the first node to the second.
    let mut drops = Vec::new();
    for (tunnel, prepared) in s.tunnels.iter().zip(&topology.tunnels) {
        match prepared {
            PreparedTunnel::Link(link) => {
                let [a, b] = link.ends;
                drops.extend([(a, b, 0.), (b, a, 0.)]);
            }
            PreparedTunnel::Fall(fall) => {
                // Water that falls into a river leaves above the last floor.
                if let Some(floor) = tunnel.passage.highest_floor()
                    && junctions.contains(&fall.source)
                {
                    head[fall.source].min = head[fall.source].min.min(floor);
                }
            }
        }
    }
    for (g, u) in s.units.iter().enumerate() {
        let [a, b] = topology.plant_of(g).ends;
        let drop = match u.mode {
            UnitMode::Generate => u.head.min.min(0.),
            UnitMode::Pump => -u.head.max,
        };
        drops.push((a, b, drop));
    }
    // A path passes each junction at most once.
    for _ in junctions.clone() {
        for &(a, b, drop) in &drops {
            if junctions.contains(&a) {
                head[a].min = head[a].min.min(head[b].min + drop);
            }
            if junctions.contains(&b) {
                head[b].max = head[b].max.max(head[a].max - drop);
            }
        }
    }
    for n in junctions.clone() {
        head[n] = intersect(head[n], limit(n));
    }
    for _ in junctions.clone() {
        for (tunnel, prepared) in s.tunnels.iter().zip(&topology.tunnels) {
            let (Some(link), None) = (prepared.link(), &tunnel.gate) else {
                continue;
            };
            let LossLaw::Pressurized(factor) = link.loss else {
                continue;
            };
            let [a, b] = link.ends;
            let loss = factor * tunnel.capacity.powi(2);
            for (n, other) in [(a, b), (b, a)] {
                if junctions.contains(&n) {
                    let near = Bounds::new(head[other].min - loss, head[other].max + loss);
                    head[n] = intersect(head[n], near);
                }
            }
        }
    }
    for (name, range) in topology.junctions.iter().zip(&head[junctions.clone()]) {
        if !(range.min.is_finite() && range.max.is_finite() && range.min <= range.max) {
            return Err(Error::Input(format!(
                "{name}: no head at this junction fits the levels around it and the limits"
            )));
        }
    }
    Ok(head)
}
