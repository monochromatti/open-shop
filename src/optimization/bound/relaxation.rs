//! Linear pressure and power envelopes shared by both stages of global search.

use crate::numerics::accuracy::EQUATION;
use crate::{
    Bounds, Error, PreparedProblem, StorageCurve,
    optimization::bound::hydraulics::{Network, PressureVariables},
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
                model.set_bounds(h, lo / self.head_unit, hi / self.head_unit)?;
                let v = self.storage[r][t] * range + (reservoir.storage.min - domain.min);
                let residual = h - lo / self.head_unit - v * (slope / self.head_unit);
                constraint!(model, error.min / self.head_unit <= residual <= error.max / self.head_unit);
                levels[r].push((h * self.head_unit).into());
            }
        }
        Ok(levels)
    }

    /// Hydraulic-cell by node, in metres. An open tunnel limits the
    /// absolute head difference to R times capacity squared. Propagate
    /// these difference inequalities along paths in either direction, and
    /// limit the head of each junction by its water balance.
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
                        // A mouth can free an end head from the friction drop.
                        let spec = &problem.case().system.tunnels[e];
                        if tunnel.positions.iter().any(|p| p.opening == 0.)
                            || spec.source_mouth.is_some()
                            || spec.target_mouth.is_some()
                        {
                            continue;
                        }
                        let resistance = tunnel
                            .positions
                            .iter()
                            .map(|p| p.resistance_max)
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
                                // Disjoint propagated intervals rule out this
                                // relaxation even when each input is valid.
                                if h.min > h.max {
                                    return Err(Error::NoSolution(format!(
                                        "no reachable head across tunnel {} in interval {j}",
                                        spec.name
                                    )));
                                }
                                h.validate("reachable head")?;
                                changed = true;
                            }
                        }
                    }
                    for n in system.reservoirs.len()..count - system.boundaries.len() {
                        let range = junction_heads(problem, n, j, &heads);
                        if range.min > range.max {
                            return Err(Error::NoSolution(format!(
                                "no head balances junction {} in interval {j}",
                                system.junctions[n - system.reservoirs.len()].name
                            )));
                        }
                        if range.min > heads[n].min || range.max < heads[n].max {
                            heads[n] = range;
                            changed = true;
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

    pub(super) fn mean_level(
        &self,
        problem: &PreparedProblem<'_>,
        r: usize,
        t: usize,
    ) -> (Expr<'m>, Bounds) {
        let reservoir = &problem.case().system.reservoirs[r];
        let range = reservoir.storage.max - reservoir.storage.min;

        let interval = self.storage_domain[r][t];
        let path = &problem.routing.storage_shape[r][t];
        // The affine envelope can be integrated along every storage
        // segment without allocating a separate vertex variable.
        let mean = problem.routing.head_rules[r][t].terms(path).fold(
            self.zero,
            |sum, (left, right, weight)| {
                let fraction = (path[left].0 + path[right].0) / 2.;
                let a = linear_expression(&path[left].1, self.columns, self.zero);
                let b = linear_expression(&path[right].1, self.columns, self.zero);
                sum + (self.storage[r][t] * (1. - fraction)
                    + self.storage[r][t + 1] * fraction
                    + (a + b) / (2. * range))
                    * weight
            },
        );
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
                    .map(|t| (head_scaled[[n, t]] * self.head_unit).into())
                    .collect()
            })
            .chain(s.boundaries.iter().map(|b| vec![self.zero + b.head; nt]))
            .collect();
        for n in 0..nr + s.junctions.len() {
            for (t, row) in domains.iter().enumerate() {
                let b = row[n];
                model.set_bounds(
                    head_scaled[[n, t]],
                    b.min / self.head_unit,
                    b.max / self.head_unit,
                )?;
            }
        }
        for r in 0..nr {
            for t in 0..nt {
                let (level, residual) = self.mean_level(problem, r, t);
                let deviation = head_scaled[[r, t]] - level / self.head_unit;
                constraint!(model, deviation >= residual.min / self.head_unit);
                constraint!(model, deviation <= residual.max / self.head_unit);
            }
        }

        for (e, intervals) in problem.data.operating.tunnels.iter().enumerate() {
            let (a, b) = problem.data.topology.tunnel_nodes[e];
            let spec = &problem.case().system.tunnels[e];
            // The drop envelopes below assume submerged ends.
            if spec.source_mouth.is_some() || spec.target_mouth.is_some() {
                continue;
            }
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
                            gate.discharge_bounds(
                                &problem.case().system.tunnels[e],
                                source,
                                target,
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
                            2. * gate.resistance_max * q.min.abs().max(q.max.abs()) * fraction
                        })
                        .fold(0., f64::max);
                    let mut range = Bounds::new(f64::INFINITY, f64::NEG_INFINITY);
                    for (gate, q) in interval.positions.iter().zip(&flows) {
                        // A continuous range admits every resistance between
                        // its extremes; the residual is linear in resistance.
                        let b = if gate.opening > 0. {
                            let low = tunnel_residual_bounds(*q, gate.resistance, slope);
                            let high = tunnel_residual_bounds(*q, gate.resistance_max, slope);
                            Bounds::new(low.min.min(high.min), low.max.max(high.max))
                        } else {
                            drop
                        };
                        range.min = range.min.min(b.min);
                        range.max = range.max.max(b.max);
                    }
                    let residual =
                        (head[a][t] - head[b][t] - self.tunnel[e][t] * slope) / self.head_unit;
                    constraint!(model, residual >= range.min / self.head_unit);
                    constraint!(model, residual <= range.max / self.head_unit);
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
                    bounds.min.min(0.) / self.head_unit,
                    bounds.max.max(0.) / self.head_unit,
                )?;
                constraint!(model, h >= on * (bounds.min / self.head_unit));
                constraint!(model, h <= on * (bounds.max / self.head_unit));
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
                let (tail_lo, tail_hi) =
                    problem.data.topology.tailwater[plant_id]
                        .as_ref()
                        .map_or((0., 0.), |curve| {
                            let limit: f64 = problem.data.topology.plant_units[plant_id]
                                .iter()
                                .map(|&g| problem.data.operating.units[g][j].flow.max)
                                .sum();
                            let range = curve.range(0., limit);
                            (range.min, range.max)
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
                let gross = (head[source][t] - outlet - tail - loss) * (sign / self.head_unit);
                let inactive = if unit.mode == crate::UnitMode::Generate {
                    a.min - true_outlet.max - tail
                } else {
                    true_outlet.min + tail - a.max
                };
                constraint!(model, h <= gross + (1. - on) * (-inactive / self.head_unit));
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
                    (head[source][t] - low_outlet - tail - lower_loss) * (sign / self.head_unit);
                let inactive = if unit.mode == crate::UnitMode::Generate {
                    a.max - true_outlet.min - tail
                } else {
                    true_outlet.max + tail - a.min
                };
                constraint!(model, h >= gross - (1. - on) * (inactive / self.head_unit));

                // The binary perspective of the four bilinear envelope
                // rows vanishes with the machine's flow and head when off.
                let (hl, hu) = (bounds.min / self.head_unit, bounds.max / self.head_unit);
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
                        constraint!(
                            model,
                            p <= (q * a + h * (self.head_unit * b) + on * c) / pscale
                        );
                    }
                }
            }
        }
        Ok((0..s.units.len())
            .map(|g| (0..nt).map(|t| on_head[[g, t]].into()).collect())
            .collect())
    }
}

pub(super) fn storage_residual_bounds(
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

pub(super) fn tunnel_residual_bounds(flow: Bounds, resistance: f64, slope: f64) -> Bounds {
    let stationary = if resistance > 0. {
        (slope / resistance) / 2.
    } else {
        0.
    };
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

/// Heads at which a junction can balance its water. Tunnels supply
///
/// ```text
///   Q(H) = Σ_e sign(h_e − H) √(|h_e − H| / R_e),
/// ```
///
/// which falls with `H`, and must equal what the units draw. The least
/// supply, from the lowest heads `h_e` through the narrowest openings, thus
/// bounds `H` from below, and the greatest supply from above.
fn junction_heads(problem: &PreparedProblem<'_>, n: usize, j: usize, heads: &[Bounds]) -> Bounds {
    let topology = &problem.data.topology;
    let mut drawn = Bounds::new(0., 0.);
    for &(g, sign) in &topology.incidence[n] {
        let flow = Bounds::new(0., problem.data.operating.units[g][j].flow.max.max(0.));
        drawn = drawn.add_scaled(-sign, flow);
    }
    let mut supplies = Vec::new();
    for &(e, _) in &topology.tunnel_incidence[n] {
        let spec = &problem.case().system.tunnels[e];
        if topology.tunnel_outfalls[e].is_some()
            || spec.source_mouth.is_some()
            || spec.target_mouth.is_some()
        {
            return heads[n];
        }
        let (a, b) = topology.tunnel_nodes[e];
        let positions = &problem.data.operating.tunnels[e][j].positions;
        let open = positions.iter().filter(|p| p.opening > 0.);
        let least = open.map(|p| p.resistance).fold(f64::INFINITY, f64::min);
        // A closed gate resists without limit.
        let greatest = positions
            .iter()
            .map(|p| match p.opening {
                0. => f64::INFINITY,
                _ => p.resistance_max,
            })
            .fold(0., f64::max);
        let capacity = problem.data.operating.tunnels[e][j].capacity;
        supplies.push((
            heads[if a == n { b } else { a }],
            [least, greatest],
            capacity,
        ));
    }
    let flow = |drop: f64, resistance: f64| match drop {
        0. => 0.,
        _ => drop.signum() * (drop.abs() / resistance).sqrt(),
    };
    let supply = |h: f64, most: bool| -> f64 {
        let through = |&(head, [least, greatest], capacity): &(Bounds, [f64; 2], f64)| {
            let drop = if most { head.max } else { head.min } - h;
            // Less resistance brings more water in, or takes more out.
            let resistance = if (drop > 0.) == most { least } else { greatest };
            flow(drop, resistance).clamp(-capacity, capacity)
        };
        supplies.iter().map(through).sum()
    };
    let mut range = heads[n];
    if supplies.is_empty() {
        return range;
    }
    // Halve the interval between a head that is excluded and one that is not.
    let limit = |excluded: f64, allowed: f64, reachable: &dyn Fn(f64) -> bool| {
        let (mut excluded, mut allowed) = (excluded, allowed);
        if reachable(excluded) {
            return excluded;
        }
        for _ in 0..40 {
            let middle = 0.5 * (excluded + allowed);
            if reachable(middle) {
                allowed = middle;
            } else {
                excluded = middle;
            }
        }
        excluded
    };
    let (low, high) = (range.min, range.max);
    range.min = limit(low, high, &|h| supply(h, false) <= drawn.max);
    range.max = limit(high, low, &|h| supply(h, true) >= drawn.min);
    range
}

/// Reservoir volumes reachable from the initial state and permitted endpoints.
/// The calculation allows flows to vary independently within their boxes.
/// `known` holds narrower ranges found otherwise.
pub(crate) struct StorageDomains {
    pub vertex: Vec<Vec<Bounds>>,
    pub cell: Vec<Vec<Bounds>>,
}

impl StorageDomains {
    pub fn new(
        problem: &PreparedProblem<'_>,
        flow: &[Bounds],
        known: Option<&[Vec<Bounds>]>,
    ) -> Result<Self, Error> {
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
            let pad = (reservoir.storage.max - reservoir.storage.min) * EQUATION
                + 32. * f64::EPSILON * reservoir.storage.min.abs().max(reservoir.storage.max.abs());
            for (range, known) in volume.iter_mut().zip(known.iter().flat_map(|k| &k[r])) {
                range.min = range.min.max(known.min - pad);
                range.max = range.max.min(known.max + pad);
            }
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
