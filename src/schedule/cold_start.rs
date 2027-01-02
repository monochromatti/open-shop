//! A quick price and water-value start for generating stations. It uses initial
//! head and a forward water budget only to guess commands; the normal physical
//! reconstruction and independent replay still decide if they are admissible.

use crate::{Controls, PreparedProblem, UnitMode, deadline::Deadline, model::Node};

impl PreparedProblem<'_> {
    pub(super) fn price_start(&self, deadline: Deadline) -> Option<Controls> {
        deadline.check().ok()?;
        let case = self.case();
        let system = &case.system;
        let topology = &self.data.topology;
        let operating = &self.data.operating;
        let intervals = case.intervals();
        // This estimate needs a known source of stored water for every unit.
        // Let the full search initialize pumps and more complicated waterways.
        if !(96..=2048).contains(&intervals)
            || system.units.is_empty()
            || system.units.iter().any(|u| u.mode != UnitMode::Generate)
            || !case.reserve_groups.is_empty()
        {
            return None;
        }
        let source = |node| {
            let mut pending = vec![node];
            let mut seen = vec![false; topology.nodes.len()];
            let mut reservoir = None;
            while let Some(node) = pending.pop() {
                deadline.check().ok()?;
                if std::mem::replace(&mut seen[node], true) {
                    continue;
                }
                match topology.nodes.node(node) {
                    Node::Reservoir(r) if reservoir.is_none() => reservoir = Some(r),
                    Node::Reservoir(_) | Node::Boundary(_) => return None,
                    Node::Junction(_) => {
                        pending.extend(topology.tunnels.iter().filter_map(|tunnel| {
                            let link = tunnel.receiving_link()?;
                            (link.ends[1] == node).then_some(link.ends[0])
                        }))
                    }
                }
            }
            reservoir
        };
        let sources: Vec<_> = topology
            .unit_plants
            .iter()
            .map(|&p| {
                let plant = &topology.plants[p];
                if matches!(topology.nodes.node(plant.ends[1]), Node::Junction(_)) {
                    return None;
                }
                source(plant.ends[0])
            })
            .collect::<Option<_>>()?;
        let heads = self.initial_heads();
        let mut storage: Vec<_> = system
            .reservoirs
            .iter()
            .map(|r| r.initial_storage)
            .collect();
        let mut controls = Controls {
            commitment: vec![vec![false; intervals]; system.units.len()],
            unit_flow: vec![vec![0.; intervals]; system.units.len()],
            river_withdrawal: vec![vec![0.; intervals]; system.rivers.len()],
            tunnel_opening: operating
                .tunnels
                .iter()
                .zip(&system.tunnels)
                .map(|(row, tunnel)| {
                    let opening = tunnel.previous_opening().unwrap_or(1.);
                    row.iter()
                        .map(|interval| {
                            interval
                                .positions
                                .iter()
                                .map(|p| opening.clamp(p.range.min, p.range.max))
                                .min_by(|a, b| (a - opening).abs().total_cmp(&(b - opening).abs()))
                                .unwrap()
                        })
                        .collect()
                })
                .collect(),
            ..Controls::default()
        };
        let mut command = vec![vec![(0., 0.); intervals]; system.units.len()];
        for (g, machine) in system.units.iter().enumerate() {
            deadline.check().ok()?;
            let reservoir = sources[g];
            let plant = &topology.plants[topology.unit_plants[g]];
            let draw = &system.reservoirs[reservoir];
            let tailwater_value =
                source(plant.ends[1]).map_or(0., |r| system.reservoirs[r].water_value);
            let marginal_water = draw.water_value - tailwater_value;
            for (t, interval) in operating.units[g].iter().enumerate() {
                deadline.check().ok()?;
                let target = match topology.nodes.node(plant.ends[1]) {
                    Node::Boundary(b) => operating.boundaries[b][t],
                    _ => heads[plant.ends[1]],
                };
                let head = |q| {
                    heads[reservoir] - plant.outlet_level(q, target) - machine.loss_factor * q * q
                };
                let power = |q| machine.power(q, head(q)).unwrap_or(0.);
                let mut q = interval.fixed_flow.unwrap_or(interval.flow.max);
                let cap = interval.fixed_power.unwrap_or(interval.power.max);
                if interval.fixed_flow.is_none()
                    && power(q) > cap
                    && power(interval.flow.min) <= cap
                {
                    let (mut low, mut high) = (interval.flow.min, q);
                    for _ in 0..24 {
                        let middle = (low + high) / 2.;
                        if power(middle) > cap {
                            high = middle;
                        } else {
                            low = middle;
                        }
                    }
                    q = low;
                }
                // A fixed command is still tested by replay; don't suggest
                // an optional start below the feasible generating range.
                let generate = power(q);
                let margin = (generate * operating.prices[t] - 3600. * q * marginal_water)
                    * (case.grid[t + 1] - case.grid[t]);
                command[g][t] = (
                    q,
                    if interval.forced == Some(false)
                        || generate <= 0.
                        || generate < interval.power.min
                    {
                        -1.
                    } else {
                        margin
                    },
                );
            }
        }
        // Sum each positive-price block once. Starting for one profitable
        // quarter-hour may lose money after a start and a stop.
        for (g, row) in command.iter_mut().enumerate() {
            let state = &operating.unit_states[g];
            let mut end = intervals;
            let mut block_income = 0.;
            for t in (0..intervals).rev() {
                if row[t].1 <= 0. {
                    end = t;
                    block_income = 0.;
                    row[t].1 = f64::NEG_INFINITY;
                } else {
                    block_income += row[t].1;
                    row[t].1 = block_income
                        - state.startup_cost[t]
                        - state.shutdown_cost.get(end).copied().unwrap_or(0.);
                }
            }
        }
        for (t, span) in case.grid.windows(2).enumerate() {
            deadline.check().ok()?;
            let dt = 3600. * (span[1] - span[0]);
            for (v, lake) in storage.iter_mut().zip(&operating.reservoirs) {
                *v += lake.inflow[t] * dt;
            }
            for (g, &r) in sources.iter().enumerate() {
                let interval = &operating.units[g][t];
                let (guess, start_income) = command[g][t];
                let running = if t == 0 {
                    operating.unit_states[g].initial.on
                } else {
                    controls.commitment[g][t - 1]
                };
                let profitable = start_income > 0.
                    || (running && start_income + operating.unit_states[g].startup_cost[t] > 0.);
                let available = (storage[r] - operating.reservoirs[r].storage[t + 1].min) / dt;
                let q = guess.min(available);
                let on = interval
                    .forced
                    .unwrap_or(profitable && q > 0. && q >= interval.flow.min);
                if on {
                    controls.commitment[g][t] = true;
                    controls.unit_flow[g][t] =
                        interval.fixed_flow.unwrap_or(q.max(interval.flow.min));
                    storage[r] -= controls.unit_flow[g][t] * dt;
                }
            }
            for (v, lake) in storage.iter_mut().zip(&operating.reservoirs) {
                *v = v.min(lake.storage[t + 1].max);
            }
        }
        Some(controls)
    }
}
