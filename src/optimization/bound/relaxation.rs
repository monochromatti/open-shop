//! Linear pressure and power envelopes shared by both stages of global search.

use crate::{
    Bounds, Error, PreparedProblem, StorageCurve,
    optimization::bound::hydraulics::{HEAD_SCALE, Network, PressureVariables},
    optimization::nlp::linear_expression,
};
use oximo::prelude::*;

impl<'m> Network<'_, 'm> {
    /// Levels that appear in a priced target have an affine enclosure in
    /// the first pass and are tied to the measured curve in the second.
    pub fn constrain_target_levels(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        storage: &StorageDomains,
    ) -> Result<Vec<Vec<Expr<'m>>>, Error> {
        let reservoirs = &problem.case().system.reservoirs;
        let vertices = &problem.mesh.vertices;
        let active = (0..reservoirs.len()).filter(|&r| problem.data.soft_limits.needs_level(r));
        let count = active.clone().count();
        variable!(model, target_level[k in 0..count, j in 0..vertices.len()]);
        let mut levels = vec![Vec::new(); reservoirs.len()];
        for (k, r) in active.enumerate() {
            let reservoir = &reservoirs[r];
            let range = reservoir.storage.max - reservoir.storage.min;
            for (j, &t) in vertices.iter().enumerate() {
                let domain = storage.vertex[r][t];
                let lo = reservoir.level.trial_level(domain.min);
                let hi = reservoir.level.trial_level(domain.max);
                let slope = if domain.max > domain.min {
                    (hi - lo) / (domain.max - domain.min)
                } else {
                    0.
                };
                let error =
                    storage_residual_bounds(&reservoir.level, domain, domain.min, lo, slope);
                let h = target_level[[k, j]];
                model.set_bounds(h, lo / HEAD_SCALE, hi / HEAD_SCALE)?;
                let v = self.storage[r][t] * range + (reservoir.storage.min - domain.min);
                let residual = h - lo / HEAD_SCALE - v * (slope / HEAD_SCALE);
                constraint!(model, error.min / HEAD_SCALE <= residual <= error.max / HEAD_SCALE);
                levels[r].push((h * HEAD_SCALE).into());
            }
        }
        Ok(levels)
    }

    /// Hydraulic-cell by node, in metres. An open tunnel limits the
    /// absolute head difference to R times capacity squared. Propagate
    /// these difference inequalities along paths in either direction.
    pub(super) fn reachable_heads(
        &self,
        problem: &PreparedProblem<'_>,
    ) -> Result<Vec<Vec<Bounds>>, Error> {
        let system = &problem.case().system;
        let topology = &problem.data.topology;
        let count = system.reservoirs.len() + system.junctions.len() + system.boundaries.len();
        problem
            .mesh
            .interval
            .iter()
            .enumerate()
            .map(|(t, &j)| {
                let mut heads: Vec<_> = (0..count)
                    .map(|n| {
                        if let Some(reservoir) = system.reservoirs.get(n) {
                            let volume = self.storage_domain[n][t];
                            Bounds::new(
                                reservoir.level.trial_level(volume.min),
                                reservoir.level.trial_level(volume.max),
                            )
                        } else {
                            problem.node_head_bounds(n, j)
                        }
                    })
                    .collect();
                // A shortest path needs at most count - 1 edges. All drop
                // bounds include zero, so cycles cannot tighten a path.
                for _ in 1..count {
                    let mut changed = false;
                    for (e, &(a, b)) in topology.tunnel_nodes.iter().enumerate() {
                        let tunnel = &problem.data.operating.tunnels[e][j];
                        if tunnel.positions.iter().any(|p| p.opening == 0.) {
                            continue;
                        }
                        let resistance = tunnel
                            .positions
                            .iter()
                            .map(|p| p.resistance)
                            .fold(0., f64::max);
                        let loss =
                            ((resistance * tunnel.capacity).next_up() * tunnel.capacity).next_up();
                        let drop = Bounds::new(
                            if topology.tunnel_outfalls[e].is_some() {
                                0.
                            } else {
                                -loss
                            },
                            loss,
                        );
                        for (from, to, sign) in [(a, b, -1.), (b, a, 1.)] {
                            let limit = heads[from].add_scaled(sign, drop);
                            let h = &mut heads[to];
                            if limit.min > h.min || limit.max < h.max {
                                h.min = h.min.max(limit.min);
                                h.max = h.max.min(limit.max);
                                h.validate("reachable head")?;
                                changed = true;
                            }
                        }
                    }
                    if !changed {
                        break;
                    }
                }
                Ok(heads)
            })
            .collect()
    }

    fn mean_level(&self, problem: &PreparedProblem<'_>, r: usize, t: usize) -> (Expr<'m>, Bounds) {
        let reservoir = &problem.case().system.reservoirs[r];
        let range = reservoir.storage.max - reservoir.storage.min;

        let interval = self.storage_domain[r][t];
        let path = &problem.routing.storage_shape[r][t];
        // The affine envelope can be integrated along every storage
        // segment without allocating a separate vertex variable.
        let mean = path.windows(2).fold(self.zero, |sum, pair| {
            let fraction = (pair[0].0 + pair[1].0) / 2.;
            let weight = pair[1].0 - pair[0].0;
            let a = linear_expression(&pair[0].1, self.columns, self.zero);
            let b = linear_expression(&pair[1].1, self.columns, self.zero);
            sum + (self.storage[r][t] * (1. - fraction)
                + self.storage[r][t + 1] * fraction
                + (a + b) / (2. * range))
                * weight
        });
        let midpoint = (interval.min + interval.max) * 0.5;
        let datum = reservoir.level.trial_level(midpoint);
        let center = (midpoint - reservoir.storage.min) / range;
        let slope = if interval.min < interval.max {
            (reservoir.level.trial_level(interval.max) - reservoir.level.trial_level(interval.min))
                / (interval.max - interval.min)
        } else {
            0.
        };
        let residual = storage_residual_bounds(&reservoir.level, interval, midpoint, datum, slope);
        (datum + (mean - center) * (slope * range), residual)
    }

    pub fn constrain_envelopes(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &[Vec<Bounds>],
    ) -> Result<PressureVariables<'m>, Error> {
        let case = problem.case();
        let s = &case.system;
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        let nr = s.reservoirs.len();
        variable!(model, head_scaled[n in 0..nr+s.junctions.len(),t in 0..nt]);
        let head: Vec<Vec<Expr<'_>>> = (0..nr + s.junctions.len())
            .map(|n| {
                (0..nt)
                    .map(|t| (head_scaled[[n, t]] * HEAD_SCALE).into())
                    .collect()
            })
            .chain(s.boundaries.iter().map(|b| vec![self.zero + b.head; nt]))
            .collect();
        for n in 0..nr + s.junctions.len() {
            for (t, row) in domains.iter().enumerate() {
                let b = row[n];
                model.set_bounds(head_scaled[[n, t]], b.min / HEAD_SCALE, b.max / HEAD_SCALE)?;
            }
        }
        for r in 0..nr {
            for t in 0..nt {
                let (level, residual) = self.mean_level(problem, r, t);
                let deviation = head_scaled[[r, t]] - level / HEAD_SCALE;
                constraint!(model, deviation >= residual.min / HEAD_SCALE);
                constraint!(model, deviation <= residual.max / HEAD_SCALE);
            }
        }

        for (e, intervals) in problem.data.operating.tunnels.iter().enumerate() {
            let (a, b) = problem.data.topology.tunnel_nodes[e];
            for (t, &j) in mesh.interval.iter().enumerate() {
                let interval = &intervals[j];
                let source = domains[t][a];
                let target = domains[t][b];
                let drop = Bounds::new(source.min - target.max, source.max - target.min);
                let capacity = Bounds::new(
                    if problem.data.topology.tunnel_outfalls[e].is_some() {
                        0.
                    } else {
                        -interval.capacity
                    },
                    interval.capacity,
                );
                let flows: Vec<_> = interval
                    .positions
                    .iter()
                    .map(|gate| {
                        if gate.opening > 0. {
                            crate::hydraulics::physics::tunnel_discharge_bounds(
                                source,
                                target,
                                gate.resistance,
                                capacity,
                            )
                        } else {
                            Bounds::new(0., 0.)
                        }
                    })
                    .collect();
                // Support lines bound all allowed gate positions. At a closed
                // gate any head drop in the physical box is allowed.
                for fraction in [0., 0.25, 0.5, 0.75, 1.] {
                    let slope = interval
                        .positions
                        .iter()
                        .zip(&flows)
                        .filter(|(gate, _)| gate.opening > 0.)
                        .map(|(gate, q)| {
                            2. * gate.resistance * q.min.abs().max(q.max.abs()) * fraction
                        })
                        .fold(0., f64::max);
                    let mut range = Bounds::new(f64::INFINITY, f64::NEG_INFINITY);
                    for (gate, q) in interval.positions.iter().zip(&flows) {
                        let b = if gate.opening > 0. {
                            tunnel_residual_bounds(*q, gate.resistance, slope)
                        } else {
                            drop
                        };
                        range.min = range.min.min(b.min);
                        range.max = range.max.max(b.max);
                    }
                    let residual =
                        (head[a][t] - head[b][t] - self.tunnel[e][t] * slope) / HEAD_SCALE;
                    constraint!(model, residual >= range.min / HEAD_SCALE);
                    constraint!(model, residual <= range.max / HEAD_SCALE);
                }
            }
        }
        let running_unit = self.constrain_power_envelopes(problem, model, &head, domains)?;
        Ok(PressureVariables {
            node: head,
            running_unit,
        })
    }

    fn constrain_power_envelopes(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        head: &[Vec<Expr<'m>>],
        domains: &[Vec<Bounds>],
    ) -> Result<Vec<Vec<Expr<'m>>>, Error> {
        let s = &problem.case().system;
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        variable!(model, on_head[g in 0..s.units.len(),t in 0..nt]);
        for (g, unit) in s.units.iter().enumerate() {
            let (source, target) = problem.data.topology.unit_nodes[g];
            let plant_id = problem.data.topology.unit_plants[g];
            let plant = &s.plants[plant_id];
            let pscale = unit.power.max.max(1.);
            for (t, &j) in mesh.interval.iter().enumerate() {
                let a = domains[t][source];
                let b = domains[t][target];
                let bounds = problem.unit_head_from_nodes(g, j, a, b);
                let limits = &problem.data.operating.units[g][j];
                let q = self.flow[g][t];
                let on = self.unit_on[g][j];
                let p = self.power[g][t] / pscale;
                let h = on_head[[g, t]];
                model.set_bounds(
                    h,
                    bounds.min.min(0.) / HEAD_SCALE,
                    bounds.max.max(0.) / HEAD_SCALE,
                )?;
                constraint!(model, h >= on * (bounds.min / HEAD_SCALE));
                constraint!(model, h <= on * (bounds.max / HEAD_SCALE));
                if bounds.max <= 0. {
                    continue;
                }

                let floor = plant.outlet_head_floor.unwrap_or(f64::NEG_INFINITY);
                // For generation use the higher of the receiving head and
                // outlet floor. For pumping the direction is reversed.
                let true_outlet = Bounds::new(b.min.max(floor), b.max.max(floor));
                let outlet = if floor >= b.max {
                    self.zero + floor
                } else if floor <= b.min || unit.mode == crate::UnitMode::Generate {
                    head[target][t]
                } else {
                    self.zero
                        + floor
                        + (head[target][t] - b.min) * ((b.max - floor) / (b.max - b.min))
                };
                let (tail_lo, tail_hi) = plant.tailwater_curve.as_ref().map_or((0., 0.), |curve| {
                    let limit: f64 = problem.data.topology.plant_units[plant_id]
                        .iter()
                        .map(|&g| problem.data.operating.units[g][j].flow.max)
                        .sum();
                    (curve.extended_value(0.), curve.extended_value(limit))
                });
                let sign = unit.mode.power_sign();
                // A valid upper bound on head for this on-state. A tangent
                // to the square supplies a lower bound on generation loss.
                let midpoint = (limits.flow.min + limits.flow.max) / 2.;
                let loss = if unit.mode == crate::UnitMode::Generate {
                    (q * (2. * midpoint) - on * (midpoint * midpoint)) * unit.loss_factor
                } else {
                    (q * (limits.flow.min + limits.flow.max)
                        - on * (limits.flow.min * limits.flow.max))
                        * unit.loss_factor
                };
                let tail = if unit.mode == crate::UnitMode::Generate {
                    tail_lo
                } else {
                    tail_hi
                };
                let gross = (head[source][t] - outlet - tail - loss) * (sign / HEAD_SCALE);
                let inactive = if unit.mode == crate::UnitMode::Generate {
                    a.min - true_outlet.max - tail
                } else {
                    true_outlet.min + tail - a.max
                };
                constraint!(model, h <= gross + (1. - on) * (-inactive / HEAD_SCALE));
                // The complementary head inequality is needed by lower
                // power bounds, in particular when pumping consumes energy.
                let low_outlet = if floor >= b.max {
                    self.zero + floor
                } else if floor <= b.min || unit.mode == crate::UnitMode::Pump {
                    head[target][t]
                } else {
                    self.zero
                        + floor
                        + (head[target][t] - b.min) * ((b.max - floor) / (b.max - b.min))
                };
                let lower_loss = if unit.mode == crate::UnitMode::Pump {
                    (q * (2. * midpoint) - on * (midpoint * midpoint)) * unit.loss_factor
                } else {
                    (q * (limits.flow.min + limits.flow.max)
                        - on * (limits.flow.min * limits.flow.max))
                        * unit.loss_factor
                };
                let tail = if unit.mode == crate::UnitMode::Pump {
                    tail_lo
                } else {
                    tail_hi
                };
                let gross =
                    (head[source][t] - low_outlet - tail - lower_loss) * (sign / HEAD_SCALE);
                let inactive = if unit.mode == crate::UnitMode::Generate {
                    a.max - true_outlet.min - tail
                } else {
                    true_outlet.max + tail - a.min
                };
                constraint!(model, h >= gross - (1. - on) * (inactive / HEAD_SCALE));

                // The binary perspective of the four bilinear envelope
                // rows vanishes with the machine's flow and head when off.
                let (hl, hu) = (bounds.min / HEAD_SCALE, bounds.max / HEAD_SCALE);
                let (ql, qu) = (limits.flow.min, limits.flow.max);
                let work = crate::hydraulics::machine::power_per_discharge_bounds(
                    unit,
                    limits.flow,
                    bounds,
                );
                if work.max.is_finite() {
                    let factor = work.max / hu / pscale;
                    constraint!(model, p <= (q * hl + h * qu - on * (hl * qu)) * factor);
                    constraint!(model, p <= (q * hu + h * ql - on * (hu * ql)) * factor);
                }
                if hl > 0. && work.min > 0. {
                    let factor = work.min / hl / pscale;
                    constraint!(model, p >= (q * hl + h * ql - on * (hl * ql)) * factor);
                    constraint!(model, p >= (q * hu + h * qu - on * (hu * qu)) * factor);
                }
                if unit.mode == crate::UnitMode::Generate
                    && let crate::Efficiency::Table(table) = &unit.efficiency
                {
                    let electrical_max = unit
                        .generator_efficiency_curve
                        .as_ref()
                        .map_or(1., |curve| {
                            curve.values().iter().copied().fold(0., f64::max)
                        });
                    for (a, b, c) in crate::optimization::bound::curves::power_planes(
                        table,
                        limits.flow,
                        bounds,
                        electrical_max,
                    ) {
                        constraint!(model, p <= (q * a + h * (HEAD_SCALE * b) + on * c) / pscale);
                    }
                }
            }
        }
        Ok((0..s.units.len())
            .map(|g| (0..nt).map(|t| on_head[[g, t]].into()).collect())
            .collect())
    }
}

fn storage_residual_bounds(
    curve: &StorageCurve,
    domain: Bounds,
    center: f64,
    datum: f64,
    slope: f64,
) -> Bounds {
    let mut range = Bounds::new(f64::INFINITY, f64::NEG_INFINITY);
    let mut sample = |x| {
        let delta = curve.trial_level(x) - datum - (x - center) * slope;
        range.min = range.min.min(delta);
        range.max = range.max.max(delta);
    };
    sample(domain.min);
    sample(domain.max);
    match curve {
        StorageCurve::Table(table) => {
            for &x in table.coordinates() {
                if domain.min < x && x < domain.max {
                    sample(x);
                }
            }
        }
        StorageCurve::Polynomial {
            curvature,
            reference_volume,
            slope: linear,
            ..
        } => {
            if *curvature != 0. {
                let x = reference_volume + (slope - linear) / (2. * curvature);
                if domain.min < x && x < domain.max {
                    sample(x);
                }
            }
        }
    }
    range
}

fn tunnel_residual_bounds(flow: Bounds, resistance: f64, slope: f64) -> Bounds {
    let stationary = (slope / resistance) / 2.;
    [
        flow.min,
        flow.max,
        stationary.clamp(flow.min, flow.max),
        (-stationary).clamp(flow.min, flow.max),
    ]
    .into_iter()
    .map(|q| q * (resistance * q.abs() - slope))
    .fold(Bounds::new(f64::INFINITY, f64::NEG_INFINITY), |b, r| {
        Bounds::new(b.min.min(r), b.max.max(r))
    })
}

/// Reservoir volumes reachable from the initial state and permitted endpoints.
/// The calculation allows flows to vary independently within their boxes.
pub(crate) struct StorageDomains {
    pub vertex: Vec<Vec<Bounds>>,
    pub cell: Vec<Vec<Bounds>>,
}

impl StorageDomains {
    pub fn new(problem: &PreparedProblem<'_>, flow: &[Bounds]) -> Result<Self, Error> {
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        let system = &problem.case().system;
        let routing = &problem.routing;
        let mut vertex = Vec::with_capacity(system.reservoirs.len());
        let mut cell = Vec::with_capacity(system.reservoirs.len());
        for (r, reservoir) in system.reservoirs.iter().enumerate() {
            let limits = &problem.data.operating.reservoirs[r];
            let initial = reservoir.initial_storage;
            let mut volume: Vec<_> = (0..=nt)
                .map(|t| match mesh.vertices.binary_search(&t) {
                    Ok(j) => limits.storage[j],
                    Err(_) => limits.interval_storage[mesh.interval[t]],
                })
                .collect();
            volume[0] = Bounds::new(initial, initial);
            let pad = (reservoir.storage.max - reservoir.storage.min) * 1e-8
                + 32. * f64::EPSILON * reservoir.storage.min.abs().max(reservoir.storage.max.abs());
            let delta: Vec<_> = (0..nt)
                .map(|t| {
                    let inflow = limits.inflow[mesh.interval[t]];
                    let mut net = routing.reservoir_net[r][t]
                        .bounds(flow)
                        .add_scaled(1., Bounds::new(inflow, inflow));
                    for &(g, sign) in &problem.data.topology.incidence[r] {
                        let value = flow[g * nt + t];
                        net = net.add_scaled(sign, value);
                    }
                    for &(e, sign) in &problem.data.topology.tunnel_incidence[r] {
                        let value = flow[(system.units.len() + e) * nt + t];
                        net = net.add_scaled(sign, value);
                    }
                    let seconds = mesh.dt[t] * 3600.;
                    Bounds::new(-pad, pad).add_scaled(seconds, net)
                })
                .collect();
            for t in 0..nt {
                volume[t + 1].min = volume[t + 1]
                    .min
                    .max((volume[t].min + delta[t].min).next_down());
                volume[t + 1].max = volume[t + 1]
                    .max
                    .min((volume[t].max + delta[t].max).next_up());
            }
            for t in (1..nt).rev() {
                volume[t].min = volume[t]
                    .min
                    .max((volume[t + 1].min - delta[t].max).next_down());
                volume[t].max = volume[t]
                    .max
                    .min((volume[t + 1].max - delta[t].min).next_up());
            }
            for range in &volume {
                range.validate(&reservoir.name)?;
            }
            let path = (0..nt)
                .map(|t| {
                    let a = volume[t];
                    let b = volume[t + 1];
                    let bounds = routing.storage_shape[r][t].iter().fold(
                        Bounds::new(f64::INFINITY, f64::NEG_INFINITY),
                        |range, (fraction, correction)| {
                            let sample = correction
                                .bounds(flow)
                                .add_scaled(1. - fraction, a)
                                .add_scaled(*fraction, b);
                            Bounds::new(range.min.min(sample.min), range.max.max(sample.max))
                        },
                    );
                    let allowed = limits.interval_storage[mesh.interval[t]];
                    Bounds::new(bounds.min.max(allowed.min), bounds.max.min(allowed.max))
                })
                .collect();
            vertex.push(volume);
            cell.push(path);
        }
        Ok(Self { vertex, cell })
    }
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

impl<'m> Network<'_, 'm> {
    pub(super) fn intake_power(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &[Vec<Bounds>],
        conversion: &[Vec<Option<super::curves::Conversion>>],
        cold_master: bool,
    ) {
        let topology = &problem.data.topology;
        let nr = problem.case().system.reservoirs.len();
        for Intake {
            root: e,
            units,
            layers,
        } in intakes(problem)
        {
            // The shared loss cuts span several pipes and repeat across
            // tangents. In the cold master keep these rows local to a
            // hydraulic step by using the reachable gross head ceiling.
            // Retain the level terms on individual pipes. Subsequent
            // bounding passes include them on the entire intake tree.
            let use_levels = !cold_master || layers.len() == 1;
            let source = topology.tunnel_nodes[e].0;
            for (t, &j) in problem.mesh.interval.iter().enumerate() {
                let tunnel = &problem.data.operating.tunnels[e][j];
                // Each layer before the first machine carries the full
                // discharge F. Hölder gives sum R_i q_i³ >= R_eq F³
                // with R_eq = 1 / (sum 1/sqrt(R_i))² for parallel pipes.
                let resistance: f64 = layers
                    .iter()
                    .map(|layer| {
                        let conductance: f64 = layer
                            .iter()
                            .map(|&edge| {
                                problem.data.operating.tunnels[edge][j]
                                    .positions
                                    .iter()
                                    .filter(|p| p.opening > 0.)
                                    .map(|p| p.resistance)
                                    .fold(f64::INFINITY, f64::min)
                                    .sqrt()
                                    .recip()
                            })
                            .sum();
                        conductance.recip().powi(2)
                    })
                    .sum();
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
                let mut min_slack = f64::INFINITY;
                for &g in &units {
                    let line = conversion[g][t].unwrap();
                    discharge = discharge + self.flow[g][t];
                    let outlet = topology.unit_nodes[g].1;
                    let gross = domains[t][source].max - domains[t][outlet].min;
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
                    let loss = resistance * x * x;
                    if 3. * loss + width <= min_slack || loss <= 0. || x <= 0. {
                        continue;
                    }
                    // Upper chord of max_{F>=0} (3 R x² + z) F - R F³.
                    let chord = if width >= 3. * loss {
                        2. * loss * x / width
                    } else {
                        let y = (x * x - width / (3. * resistance)).max(0.).sqrt();
                        (2. / 3.) * (x * x + x * y + y * y) / (x + y)
                    };
                    constraint!(
                        model,
                        excess + (discharge * 3. - 2. * x) * (slope * loss) <= z * (slope * chord)
                    );
                }
            }
        }
    }
}
