//! Power envelopes for exclusively supplied generating trees.
//! Flow is in m³/s, head in metres and electrical power in MW.
use super::{curves::Conversion, hydraulics::Network};
use crate::{Bounds, PreparedProblem};
use oximo::prelude::*;

/// Every layer before the first machine carries the full discharge F.
/// Hölder gives sum R_i q_i³ >= R_eq F³ within each parallel layer.
/// A closed pipe contributes zero conductance and a lossless path
/// makes its layer resistance zero.
fn series_resistance(
    layers: &[Vec<usize>],
    resistance: impl Fn(usize) -> f64,
    mut branch_share: impl FnMut(usize, f64),
) -> f64 {
    let mut total = 0.;
    for layer in layers {
        let conductance = |edge| resistance(edge).sqrt().recip();
        let sum = layer.iter().copied().map(conductance).sum::<f64>();
        let equivalent = sum.recip().powi(2);
        total += equivalent;
        // At the minimum-loss split the share of flow (and of
        // dissipation) carried by each branch is proportional to 1/√R.
        if equivalent.is_finite() && equivalent > 0. {
            for &edge in layer {
                branch_share(edge, equivalent * (conductance(edge) / sum));
            }
        }
    }
    total
}

/// For z in [-width,0], bound z F - R F³ above by
/// (2 x - 3 F) loss + chord z. The chord spans the endpoint
/// maxima over F >= 0. Rationalizing the difference avoids
/// cancellation as the head range collapses.
fn loss_support(resistance: f64, x: f64, width: f64) -> Option<(f64, f64)> {
    let loss = resistance * x * x;
    if x <= 0. || loss <= 0. || !loss.is_finite() {
        return None;
    }
    let chord = if width >= 3. * loss {
        2. * loss * x / width
    } else {
        let y = (x * x - width / (3. * resistance)).max(0.).sqrt();
        (2. / 3.) * (x * x + x * y + y * y) / (x + y)
    };
    Some((loss, chord))
}

/// Find the generating units supplied exclusively by each tunnel.
/// Junction conservation then gives F = sum q, even for a branching
/// penstock. A second supply, cycle or pump invalidates this identity.
struct Intake {
    root: usize,
    units: Vec<usize>,
    layers: Vec<Vec<usize>>,
}

fn intakes(problem: &PreparedProblem<'_>) -> Vec<Intake> {
    let topology = &problem.data.topology;
    let system = &problem.case().system;
    let n = system.reservoirs.len();
    let mut result = Vec::new();
    'root: for root in 0..system.tunnels.len() {
        let mut units = Vec::new();
        let mut pending = vec![(root, 0)];
        let mut layers = Vec::<Vec<usize>>::new();
        let mut depth = usize::MAX;
        while let Some((e, d)) = pending.pop() {
            if layers.len() == d {
                layers.push(Vec::new());
            }
            layers[d].push(e);
            let v = topology.tunnel_nodes[e].1;
            if !(n..n + system.junctions.len()).contains(&v)
                || topology.tunnel_outfalls[e].is_some()
            {
                continue 'root;
            }
            for &(g, sign) in &topology.incidence[v] {
                if sign > 0. || system.units[g].mode != crate::UnitMode::Generate {
                    continue 'root;
                }
                depth = depth.min(d);
                units.push(g);
            }
            for &(other, sign) in &topology.tunnel_incidence[v] {
                if other != e {
                    if sign > 0. || other == root {
                        continue 'root;
                    }
                    pending.push((other, d + 1));
                }
            }
        }
        if !units.is_empty() {
            layers.truncate(depth + 1);
            result.push(Intake {
                root,
                units,
                layers,
            });
        }
    }
    result
}

/// A positive draw at a junction with no injections requires at least one
/// incoming tunnel flow. If all pipes connect to the same reservoir, its
/// mean level bounds the junction head regardless of pipe orientation.
/// No head ordering is assumed for an isolated junction at zero discharge.
fn supply_reservoir(problem: &PreparedProblem<'_>, node: usize) -> Option<usize> {
    let nr = problem.case().system.reservoirs.len();
    if node < nr {
        return Some(node);
    }
    let topology = &problem.data.topology;
    if topology
        .incidence
        .get(node)?
        .iter()
        .any(|&(_, sign)| sign > 0.)
    {
        return None;
    }
    let pipes = &topology.tunnel_incidence[node];
    let other_end = |e: usize| {
        let (a, b) = topology.tunnel_nodes[e];
        if a == node { b } else { a }
    };
    let source = other_end(pipes.first()?.0);
    (source < nr
        && pipes
            .iter()
            .all(|&(e, _)| topology.tunnel_outfalls[e].is_none() && other_end(e) == source))
    .then_some(source)
}

/// A global level ceiling H <= base + rise*x, where x is the stored
/// fraction. Only the part above base consumes the drawdown budget.
struct Drawdown<'m> {
    base: f64,
    remaining: Expr<'m>,
}

impl<'m> Network<'_, 'm> {
    /// Bound the integral of withdrawal times stored fraction. Local
    /// inflow is prescribed. After summing over the reservoir and its
    /// exclusively supplied junctions, internal tunnel flows cancel.
    fn drawdown(&self, problem: &PreparedProblem<'_>, r: usize) -> Option<Drawdown<'m>> {
        let topology = &problem.data.topology;
        if topology.incidence[r].iter().any(|&(_, sign)| sign > 0.) {
            return None;
        }
        for &(e, _) in &topology.tunnel_incidence[r] {
            let (a, b) = topology.tunnel_nodes[e];
            let other = if a == r { b } else { a };
            if topology.tunnel_outfalls[e].is_some() || supply_reservoir(problem, other) != Some(r)
            {
                return None;
            }
        }
        let lake = &problem.case().system.reservoirs[r];
        let volume = lake.storage;
        let span = volume.max - volume.min;
        let lo = lake.level.trial_level(volume.min);
        let rise = lake.level.trial_level(volume.max) - lo;
        if rise <= 0. {
            return None;
        }
        let error = super::relaxation::storage_residual_bounds(
            &lake.level,
            volume,
            volume.min,
            lo,
            rise / span,
        );
        let initial = (lake.initial_storage - volume.min) / span;
        // dt*q*mean(x) = dt*inflow*mean(x) + span*(x0²-x1²)/7200.
        // Interior squares telescope and the terminal square is nonnegative.
        let mut remaining = self.zero + span * initial.powi(2) / 7200.;
        for (t, &j) in problem.mesh.interval.iter().enumerate() {
            let river = &problem.routing.reservoir_net[r][t];
            if !river.coefficients.is_empty()
                || problem.routing.storage_shape[r][t]
                    .iter()
                    .any(|(_, correction)| {
                        correction.constant != 0. || !correction.coefficients.is_empty()
                    })
            {
                return None;
            }
            let inflow = problem.data.operating.reservoirs[r].inflow[j] + river.constant;
            let mean = (self.storage[r][t] + self.storage[r][t + 1]) * 0.5;
            remaining = remaining + mean * (inflow * problem.mesh.dt[t]);
        }
        Some(Drawdown {
            base: lo + error.max,
            remaining: remaining * rise,
        })
    }

    /// Project the upper McCormick planes for discharge times reservoir
    /// level directly into the master. No additional variables are needed.
    pub(super) fn reservoir_power(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &[Vec<Bounds>],
    ) {
        let topology = &problem.data.topology;
        let system = &problem.case().system;
        let mut budgets = std::collections::BTreeMap::new();
        for (g, unit) in system.units.iter().enumerate() {
            let crate::Efficiency::Quadratic { peak, .. } = unit.efficiency else {
                continue;
            };
            if unit.mode != crate::UnitMode::Generate
                || unit.head.min < 0.
                || topology.tailwater[topology.unit_plants[g]].is_some()
                || unit.generator_efficiency_curve.is_some()
            {
                continue;
            }
            let (a, b) = topology.unit_nodes[g];
            let Some(r) = supply_reservoir(problem, a) else {
                continue;
            };
            let factor = 0.00981 * peak;
            let budget = budgets
                .entry(r)
                .or_insert_with(|| self.drawdown(problem, r));
            for (t, &j) in problem.mesh.interval.iter().enumerate() {
                let q = self.flow[g][t];
                let p = self.power[g][t];
                let capacity = problem.data.operating.units[g][j].flow.max;
                let h = domains[t][r];
                let tail = domains[t][b].min;
                if let Some(budget) = budget {
                    // Each eligible unit uses at most q*mean(x). Other
                    // withdrawals are nonnegative and can be omitted.
                    let use_above_base = p / factor - q * (budget.base - tail);
                    budget.remaining = budget.remaining - use_above_base * problem.mesh.dt[t];
                }
                // Direct reservoir withdrawals already have this ceiling.
                if r != a {
                    constraint!(model, p <= q * (factor * (h.max - tail)));
                }
                if h.min < h.max {
                    let (mean, error) = self.mean_level(problem, r, t);
                    // q (H - h_min) <= capacity (H - h_min).
                    let excess = mean + (error.max - h.min);
                    constraint!(
                        model,
                        p <= (q * (h.min - tail) + excess * capacity) * factor
                    );
                }
            }
        }
        for budget in budgets.into_values().flatten() {
            constraint!(
                model,
                budget.remaining / super::hydraulics::HEAD_SCALE >= 0.
            );
        }
    }

    pub(super) fn intake_power(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &[Vec<Bounds>],
        conversion: &[Vec<Option<Conversion>>],
        cold_master: bool,
    ) {
        let topology = &problem.data.topology;
        let nr = problem.case().system.reservoirs.len();
        let trees = intakes(problem);
        // A branch supplying just one plant has zero flow when that plant is off.
        let mut branch_plant = vec![None; topology.tunnel_nodes.len()];
        for tree in &trees {
            let plant = topology.unit_plants[tree.units[0]];
            if tree.units.iter().all(|&g| topology.unit_plants[g] == plant) {
                branch_plant[tree.root] = Some(plant);
            }
        }
        for Intake {
            root: e,
            units,
            layers,
        } in trees
        {
            // In cold search project every intake onto its reachable gross
            // head ceiling. The resulting loss supports are local in time.
            // Tightening restores the dependence on both storage endpoints.
            let use_levels = !cold_master;
            let source = topology.tunnel_nodes[e].0;
            for (t, &j) in problem.mesh.interval.iter().enumerate() {
                let tunnel = &problem.data.operating.tunnels[e][j];
                let mut idle_resistance = self.zero;
                let resistance = series_resistance(
                    &layers,
                    |edge| {
                        problem.data.operating.tunnels[edge][j]
                            .positions
                            .iter()
                            .filter(|p| p.opening > 0.)
                            .map(|p| p.resistance)
                            .fold(f64::INFINITY, f64::min)
                    },
                    |edge, share| {
                        if use_levels && let Some(p) = branch_plant[edge] {
                            idle_resistance = idle_resistance + (1. - self.plant_on[p][j]) * share;
                        }
                    },
                );
                if !resistance.is_finite() || resistance <= 0. {
                    continue;
                }
                let slope = units
                    .iter()
                    .map(|&g| conversion[g][t].map_or(0., |p| p.slope))
                    .fold(f64::INFINITY, f64::min);
                if slope <= 0. {
                    continue;
                }
                let mut excess = self.zero;
                let mut discharge = self.zero;
                let mut floor_loss = self.zero;
                let mut floor_binds = false;
                let mut min_slack = f64::INFINITY;
                for &g in &units {
                    let line = conversion[g][t].unwrap();
                    discharge = discharge + self.flow[g][t];
                    let outlet = topology.unit_nodes[g].1;
                    let lower = domains[t][outlet].min;
                    if use_levels
                        && let Some(floor) =
                            problem.case().system.plants[topology.unit_plants[g]].outlet_head_floor
                        && floor > lower
                    {
                        floor_binds = true;
                        floor_loss = floor_loss + self.flow[g][t] * (slope * (floor - lower));
                    }
                    let gross = domains[t][source].max - lower;
                    min_slack = min_slack.min(gross - line.head);
                    excess = excess + self.power[g][t]
                        - self.flow[g][t] * (line.peak + slope * (gross - line.head));
                }
                // Relative to the independent head maxima, the common
                // gross head changes by z in [-width,0]. Bound z from
                // above with the same affine level envelopes as spatial search.
                let mut z = self.zero;
                let mut width = 0.;
                if use_levels && source < nr {
                    let (level, error) = self.mean_level(problem, source, t);
                    let h = domains[t][source];
                    z = z + level + (error.max - h.max);
                    width += h.max - h.min;
                }
                let outlet = topology.unit_nodes[units[0]].1;
                if use_levels
                    && outlet < nr
                    && units.iter().all(|&g| topology.unit_nodes[g].1 == outlet)
                {
                    let (level, error) = self.mean_level(problem, outlet, t);
                    let h = domains[t][outlet];
                    z = z - level + (h.min - error.min);
                    width += h.max - h.min;
                }
                // A finer set of supports pays off for parallel penstocks.
                // Each support holds for every discharge, including zero.
                let segments = if layers.len() > 1 { 8 } else { 1 };
                for k in 1..=segments {
                    let x = (k as f64 / segments as f64) * tunnel.capacity;
                    let Some((loss, chord)) = loss_support(resistance, x, width) else {
                        continue;
                    };
                    if 3. * loss + width <= min_slack {
                        continue;
                    }
                    let tangent = excess + (discharge * 3. - 2. * x) * (slope * loss);
                    constraint!(model, tangent <= z * (slope * chord));
                    // At fixed gross head the cubic tangent also prices commitment.
                    // An idle branch contributes neither flow nor the intercept
                    // 2 Rᵢ xᵢ³ at the minimum-loss split. Keep this projection
                    // separate from the chord in the variable level above.
                    if use_levels && (floor_binds || layers.len() > 1) {
                        let idle_loss = idle_resistance * (2. * slope * x * x * x);
                        constraint!(model, tangent + floor_loss + idle_loss <= 0.);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_loss_supports_cover_head_and_discharge_together() {
        let mut shares = [0.; 3];
        let resistance = series_resistance(
            &[vec![0], vec![1, 2]],
            |i| [0.05, 0.2, 0.05][i],
            |i, r| shares[i] = r,
        );
        assert!((shares.iter().sum::<f64>() - resistance).abs() < 1e-14);
        assert!((shares[2] - 2. * shares[1]).abs() < 1e-14);
        // At 1:2 splitting, the parallel branches have equal head loss.
        assert!((resistance * 144. - 10.4).abs() < 1e-12);
        for x in [0.5, 4., 12.] {
            let threshold = 3. * resistance * x * x;
            for width in [0., 1e-12, threshold / 2., threshold, 2. * threshold] {
                let (loss, chord) = loss_support(resistance, x, width).unwrap();
                for i in 0..=48 {
                    let flow = f64::from(i) / 4.;
                    for z in [-width, -width / 2., 0.] {
                        let exact = flow * (z - resistance * flow * flow);
                        let upper = (2. * x - 3. * flow) * loss + chord * z;
                        assert!(exact <= upper + 1e-11);
                    }
                }
            }
        }
    }
}
