//! Linear pressure and power envelopes shared by both stages of global search.

use crate::hydraulics::passage::LossLaw;
use crate::numerics::accuracy::EQUATION;
use crate::{
    Bounds, Error, PreparedProblem, StorageCurve,
    model::Node,
    optimization::bound::hydraulics::{Network, PressureVariables},
    optimization::nlp::linear_expression,
};
use oximo::prelude::*;

impl<'m> Network<'_, 'm> {
    /// Levels that appear in a limit have an affine enclosure in
    /// the first pass and are tied to the measured curve in the second.
    pub fn constrain_target_levels(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        storage: &StorageDomains,
    ) -> Result<Vec<Vec<Expr<'m>>>, Error> {
        let reservoirs = &problem.case().system.reservoirs;
        let vertices = &problem.mesh.vertices;
        let active = (0..reservoirs.len()).filter(|&r| problem.limits.needs_level(r));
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
        let nodes = topology.nodes;
        let count = nodes.len();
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
                    for (e, prepared) in topology.tunnels.iter().enumerate() {
                        let tunnel = &problem.data.operating.tunnels[e][j];
                        let spec = &problem.case().system.tunnels[e];
                        // A shut gate and a free fall leave the ends unlinked.
                        let Some(link) = prepared.link() else {
                            continue;
                        };
                        let [a, b] = link.ends;
                        if tunnel.positions.iter().any(|p| !p.conducts) {
                            continue;
                        }
                        // A dry passage lets the lower level fall freely.
                        if let LossLaw::MixedRegime(passage) = &link.loss {
                            let narrowest = tunnel.positions.iter().map(|p| p.range.min);
                            let law = passage.law(narrowest.fold(1., f64::min));
                            for (from, to, sign) in [(a, b, -1.), (b, a, 1.)] {
                                let limit = law.needed(heads[from].max, sign * tunnel.capacity);
                                if limit < heads[to].max {
                                    heads[to].max = limit;
                                    if heads[to].min > limit {
                                        return Err(Error::Infeasible(format!(
                                            "no reachable head across tunnel {} in interval {j}",
                                            spec.name
                                        )));
                                    }
                                    changed = true;
                                }
                            }
                            continue;
                        }
                        let resistance = tunnel
                            .positions
                            .iter()
                            .map(|p| p.resistance_max)
                            .fold(0., f64::max);
                        let loss =
                            ((resistance * tunnel.capacity).next_up() * tunnel.capacity).next_up();
                        let drop = Bounds::new(if link.river.is_some() { 0. } else { -loss }, loss);
                        for (from, to, sign) in [(a, b, -1.), (b, a, 1.)] {
                            let limit = heads[from].add_scaled(sign, drop);
                            let h = &mut heads[to];
                            if limit.min > h.min || limit.max < h.max {
                                h.min = h.min.max(limit.min);
                                h.max = h.max.min(limit.max);
                                // Disjoint propagated intervals rule out this
                                // relaxation even when each input is valid.
                                if h.min > h.max {
                                    return Err(Error::Infeasible(format!(
                                        "no reachable head across tunnel {} in interval {j}",
                                        spec.name
                                    )));
                                }
                                h.validate("reachable head")?;
                                changed = true;
                            }
                        }
                    }
                    for (n, junction) in nodes.junctions().zip(&topology.junctions) {
                        let range = junction_heads(problem, n, j, &heads);
                        if range.min > range.max {
                            return Err(Error::Infeasible(format!(
                                "no head balances junction {junction} in interval {j}",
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
        let mean = mean + self.wander[r][t].total;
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

    pub fn constrain_envelopes<'b>(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &'b [Vec<Bounds>],
    ) -> Result<PressureVariables<'b, 'm>, Error> {
        let case = problem.case();
        let s = &case.system;
        let mesh = &problem.mesh;
        let nt = mesh.dt.len();
        let nr = s.reservoirs.len();
        variable!(model, head_scaled[n in problem.data.topology.nodes.balanced(),t in 0..nt]);
        let nodes = problem.data.topology.nodes;
        let head: Vec<Vec<Expr<'_>>> = (nodes.iter().enumerate())
            .map(|(n, node)| match node {
                Node::Boundary(b) => {
                    let heads = &problem.data.operating.boundaries[b];
                    let cells = mesh.interval.iter();
                    cells.map(|&j| self.zero + heads[j]).collect()
                }
                _ => (0..nt)
                    .map(|t| (head_scaled[[n, t]] * self.head_unit).into())
                    .collect(),
            })
            .collect();
        for n in nodes.balanced() {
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
            // The drop envelopes below assume a full tunnel. The planes around a
            // passage are already in the model.
            let Some(link) = problem.data.topology.tunnels[e].link() else {
                continue;
            };
            let LossLaw::Pressurized(_) = link.loss else {
                continue;
            };
            for (t, &j) in mesh.interval.iter().enumerate() {
                let interval = &intervals[j];
                let [source, target] = link.ends.map(|n| domains[t][n]);
                let drop = Bounds::new(source.min - target.max, source.max - target.min);
                let capacity = interval.flows();
                let flows: Vec<_> = interval
                    .positions
                    .iter()
                    .map(|gate| problem.tunnel_flow_range(e, gate, |n| domains[t][n], capacity))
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
                    let [a, b] = link.ends.map(|n| head[n][t]);
                    let residual = (a - b - self.tunnel[e][t] * slope) / self.head_unit;
                    constraint!(model, residual >= range.min / self.head_unit);
                    constraint!(model, residual <= range.max / self.head_unit);
                }
            }
        }
        let running_unit = self.constrain_power_envelopes(problem, model, &head, domains)?;
        Ok(PressureVariables {
            node: head,
            range: domains,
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
            let plant = problem.data.topology.plant_of(g);
            let [source, target] = plant.ends;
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

                // The level behind the machines lies between `E_low`, for no
                // flow, and a line `E_high` for the greatest flow. Generation
                // gains the most head from the lower one, pumping the least.
                let limit: f64 = plant
                    .units
                    .iter()
                    .map(|&g| problem.data.operating.units[g][j].flow.max)
                    .sum();
                let least = plant.outlet_levels(Bounds::new(0., 0.), b);
                let low_outlet = if least.min >= least.max {
                    self.zero + least.min
                } else {
                    head[target][t]
                };
                let [base, slope] = plant
                    .outlet
                    .as_ref()
                    .map_or([b.min, 1.], |outlet| outlet.line_above_outlet(limit, b));
                let high_outlet = if plant.outlet.is_none() {
                    head[target][t]
                } else {
                    self.zero + base + (head[target][t] - b.min) * slope
                };
                let highest = base.max(base + slope * (b.max - b.min));
                let generates = unit.mode == crate::UnitMode::Generate;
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
                let outlet = if generates { low_outlet } else { high_outlet };
                let gross = (head[source][t] - outlet - loss) * (sign / self.head_unit);
                let inactive = if generates {
                    a.min - highest
                } else {
                    least.min - a.max
                };
                constraint!(model, h <= gross + (1. - on) * (-inactive / self.head_unit));
                // The complementary head inequality is needed by lower
                // power bounds, in particular when pumping consumes energy.
                let lower_loss = if unit.mode == crate::UnitMode::Pump {
                    (q * (2. * midpoint) - on * (midpoint * midpoint)) * unit.loss_factor
                } else {
                    (q * (limits.flow.min + limits.flow.max)
                        - on * (limits.flow.min * limits.flow.max))
                        * unit.loss_factor
                };
                let outlet = if generates { high_outlet } else { low_outlet };
                let gross = (head[source][t] - outlet - lower_loss) * (sign / self.head_unit);
                let inactive = if generates {
                    a.max - least.min
                } else {
                    highest - a.min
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
                    let electrical_max = unit.electrical_efficiency.range(unit.power).max;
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
/// which falls with `H`, and must equal what the units draw. A tunnel that
/// discharges into a river only takes water: its term is at most zero. The least
/// supply, from the lowest heads `h_e` through the narrowest openings, thus
/// bounds `H` from below, and the greatest supply from above.
fn junction_heads(problem: &PreparedProblem<'_>, n: usize, j: usize, heads: &[Bounds]) -> Bounds {
    let topology = &problem.data.topology;
    let mut drawn = Bounds::new(0., 0.);
    for &(g, sign) in &topology.unit_incidence[n] {
        let flow = Bounds::new(0., problem.data.operating.units[g][j].flow.max.max(0.));
        drawn = drawn.add_scaled(-sign, flow);
    }
    let mut supplies = Vec::new();
    for &(e, _) in &topology.tunnel_incidence[n] {
        let Some(link) = topology.tunnels[e].link() else {
            return heads[n];
        };
        let LossLaw::Pressurized(_) = link.loss else {
            return heads[n];
        };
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
        let inflow = if link.river.is_some() { 0. } else { capacity };
        let supply = Bounds::new(-capacity, inflow);
        supplies.push((heads[link.across(n)], [least, greatest], supply));
    }
    let flow = |drop: f64, resistance: f64| match drop {
        0. => 0.,
        _ => drop.signum() * (drop.abs() / resistance).sqrt(),
    };
    let supply = |h: f64, most: bool| -> f64 {
        let through = |&(head, [least, greatest], supply): &(Bounds, [f64; 2], Bounds)| {
            let drop = if most { head.max } else { head.min } - h;
            // Less resistance brings more water in, or takes more out.
            let resistance = if (drop > 0.) == most { least } else { greatest };
            flow(drop, resistance).clamp(supply.min, supply.max)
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
/// Flows vary independently within their boxes, except that a tunnel obeys its
/// law at the level of the lake it drains or fills. Over a step of length `Δt`
///
/// ```text
///   V₁ = V₀ + Δt (n + q(h̄)),      h̄ = mean level between V₀ and V₁,
/// ```
///
/// with net tunnel inflow `q`, which falls as the lake rises, and all other net
/// inflow `n`. For `V₀` in a cell `[a, b]` and any trial volume `U`, either
/// `V₁ ≥ U` or `V₁` is less and the mean level at most that of `b` and `U`:
///
/// ```text
///   V₁ ≥ min { U, a + Δt (min n + min q(h̄(b, U))) }.
/// ```
///
/// The greatest volume follows in the same way with the signs exchanged.
/// `known` holds narrower ranges found otherwise.
pub(crate) struct StorageDomains {
    pub vertex: Vec<Vec<Bounds>>,
    pub cell: Vec<Vec<Bounds>>,
    /// Net inflow over each step through flows that follow the levels, m³/s.
    pub free: Vec<Vec<Bounds>>,
    /// Greatest arrival through rivers from flows that follow the levels, m³/s.
    pub inlet: Vec<f64>,
}

pub(crate) fn tog(c: char) -> bool {
    std::env::var("TOG").is_ok_and(|s| s.contains(c))
}
/// The tunnels at one lake over one step.
struct TunnelInflow<'a> {
    problem: &'a PreparedProblem<'a>,
    flow: &'a [Bounds],
    r: usize,
    inlet: f64,
    t: usize,
    /// Head of every node over the step.
    heads: &'a [Bounds],
}

impl TunnelInflow<'_> {
    /// Net inflow if the lake's mean level is `level`, or at any level.
    fn at(&self, level: Option<f64>) -> Bounds {
        let problem = self.problem;
        let topology = &problem.data.topology;
        let j = problem.mesh.interval[self.t];
        let mut net = Bounds::new(0., 0.);
        for &(e, sign) in &topology.tunnel_incidence[self.r] {
            let mut range = self.flow[problem.routing.discharges.tunnel(e, self.t)];
            if let Some(level) = level {
                let head = |n: usize| {
                    if n == self.r {
                        Bounds::new(level, level)
                    } else {
                        self.heads[n]
                    }
                };
                range = problem.tunnel_flows(e, j, head, range);
            }
            net = net.add_scaled(sign, range);
        }
        net
    }

    /// Limit on the volume after the step, from `start` and the other net inflow
    /// in `rest`: the least, or else the greatest. See [`StorageDomains`].
    fn limit(&self, start: Bounds, rest: Bounds, least: bool) -> f64 {
        let side = if least { 1. } else { -1. };
        let low = |b: Bounds| if least { b.min } else { -b.max };
        let level = &self.problem.case().system.reservoirs[self.r].level;
        let seconds = 3600. * self.problem.mesh.dt[self.t];
        // How far arrivals lift the lake above their mean, or lower it below.
        let path = &self.problem.routing.storage_shape[self.r][self.t];
        let swing = path
            .iter()
            .map(|(_, c)| {
                let c = c.bounds(self.flow);
                if least { c.max } else { -c.min }
            })
            .fold(0., f64::max)
            + 0.25 * seconds * self.inlet;
        // `side` turns both limits into the least of `side * V`.
        let gain = |u: f64| {
            let level = level.trial_level(side * (u + swing));
            seconds * (low(rest) + low(self.at(Some(level))))
        };
        let from = low(start);
        let any = from + seconds * (low(rest) + low(self.at(None)));
        if tog('L') {
            return side * any;
        }
        let here = gain(from);
        // Rising: the largest U with U <= from + gain(U). Falling: the volume at
        // which the lake stops, but no lower than the present rate leads.
        let (mut lo, mut hi, reaches): (f64, f64, &dyn Fn(f64) -> bool) = if here >= 0. {
            (from, from + here, &|u| u <= from + gain(u))
        } else {
            (from + here, from, &|u| gain(u) >= 0.)
        };
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if reaches(mid) { lo = mid } else { hi = mid }
        }
        side * lo.max(any)
    }
}

/// Range of a lake's net inflow through tunnels and pumps of fixed speed.
fn free_inflow(problem: &PreparedProblem<'_>, flow: &[Bounds], r: usize, t: usize) -> Bounds {
    let topology = &problem.data.topology;
    let discharges = &problem.routing.discharges;
    let pumps = topology.unit_incidence[r]
        .iter()
        .filter(|&&(g, _)| problem.case().system.units[g].pump_characteristic.is_some())
        .map(|&(g, sign)| (discharges.unit(g, t), sign));
    let tunnels =
        (topology.tunnel_incidence[r].iter()).map(|&(e, sign)| (discharges.tunnel(e, t), sign));
    pumps
        .chain(tunnels)
        .fold(Bounds::new(0., 0.), |net, (k, sign)| {
            net.add_scaled(sign, flow[k])
        })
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
        let topology = &problem.data.topology;
        let routing = &problem.routing;
        let nr = system.reservoirs.len();
        let pads: Vec<f64> = system
            .reservoirs
            .iter()
            .map(|reservoir| {
                let storage = reservoir.storage;
                (storage.max - storage.min) * EQUATION
                    + 32. * f64::EPSILON * storage.min.abs().max(storage.max.abs())
            })
            .collect();
        let inlets = super::timing::inlets(problem);
        let inlet: Vec<f64> = inlets
            .iter()
            .map(|i| super::timing::greatest_rate(problem, i, flow))
            .collect();
        let mut vertex: Vec<Vec<Bounds>> = Vec::with_capacity(nr);
        // Net inflow other than through tunnels.
        let mut rest: Vec<Vec<Bounds>> = Vec::with_capacity(nr);
        for (r, reservoir) in system.reservoirs.iter().enumerate() {
            let limits = &problem.data.operating.reservoirs[r];
            let mut volume: Vec<_> = (0..=nt).map(|t| limits.storage_at(mesh, t)).collect();
            volume[0] = Bounds::new(reservoir.initial_storage, reservoir.initial_storage);
            for (range, known) in volume.iter_mut().zip(known.iter().flat_map(|k| &k[r])) {
                range.min = range.min.max(known.min - pads[r]);
                range.max = range.max.min(known.max + pads[r]);
            }
            vertex.push(volume);
            let net = |t: usize| {
                let inflow = limits.inflow[mesh.interval[t]];
                let net = routing.reservoir_net[r][t]
                    .bounds(flow)
                    .add_scaled(1., Bounds::new(inflow, inflow));
                let lead = |k| super::timing::greatest_lead(problem, &inlets[r], flow, k);
                let shift = inlet[r].min((lead(t) + lead(t + 1)) / (3600. * mesh.dt[t]));
                let net = Bounds::new(net.min - shift, net.max + shift);
                topology.unit_incidence[r]
                    .iter()
                    .fold(net, |net, &(g, sign)| {
                        net.add_scaled(sign, flow[routing.discharges.unit(g, t)])
                    })
            };
            rest.push((0..nt).map(net).collect());
        }
        let nodes = problem.data.topology.nodes.len();
        // Change of volume over a step, whatever the levels.
        let change: Vec<Vec<Bounds>> = (0..nr)
            .map(|r| {
                let pad = Bounds::new(-pads[r], pads[r]);
                (0..nt)
                    .map(|t| {
                        let net = rest[r][t].add_scaled(
                            1.,
                            TunnelInflow {
                                problem,
                                flow,
                                r,
                                t,
                                heads: &[],
                                inlet: 0.,
                            }
                            .at(None),
                        );
                        pad.add_scaled(mesh.dt[t] * 3600., net)
                    })
                    .collect()
            })
            .collect();
        // Free flows can vary within a step.
        let free: Vec<Vec<Bounds>> = (0..nr)
            .map(|r| {
                (0..nt)
                    .map(|t| {
                        let net = free_inflow(problem, flow, r, t);
                        Bounds::new(net.min - inlet[r], net.max + inlet[r])
                    })
                    .collect()
            })
            .collect();
        // Volumes that a lake can have during a step.
        let during = |r: usize, t: usize, volume: &[Bounds]| {
            let (a, b) = (volume[t], volume[t + 1]);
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
            let peak = if tog('C') { 1e9 } else { 1. }
                * 900.
                * mesh.dt[t]
                * (free[r][t].max - free[r][t].min);
            let bounds = Bounds::new(bounds.min - peak, bounds.max + peak);
            let allowed = problem.data.operating.reservoirs[r].interval_storage[mesh.interval[t]];
            Bounds::new(bounds.min.max(allowed.min), bounds.max.min(allowed.max))
        };
        for t in 0..nt {
            for (volume, change) in vertex.iter_mut().zip(&change) {
                let (from, by) = (volume[t], change[t]);
                let next = &mut volume[t + 1];
                next.min = next.min.max((from.min + by.min).next_down());
                next.max = next.max.min((from.max + by.max).next_up());
            }
            let mut heads: Vec<Bounds> = (0..nodes)
                .map(|n| problem.node_head_bounds(n, mesh.interval[t]))
                .collect();
            for (r, lake) in system.reservoirs.iter().enumerate() {
                let volumes = during(r, t, &vertex[r]);
                heads[r] = Bounds::new(
                    lake.level.trial_level(volumes.min),
                    lake.level.trial_level(volumes.max),
                );
            }
            for r in (0..nr).filter(|&r| !topology.tunnel_incidence[r].is_empty()) {
                let tunnels = TunnelInflow {
                    problem,
                    flow,
                    r,
                    t,
                    heads: &heads,
                    inlet: inlet[r],
                };
                let start = vertex[r][t];
                let least = tunnels.limit(start, rest[r][t], true) - pads[r];
                let greatest = tunnels.limit(start, rest[r][t], false) + pads[r];
                if tog('D') {
                    eprintln!(
                        "t{t} r{r} start {start:?} rest {:?} heads {:?} least {least} greatest {greatest}",
                        rest[r][t],
                        &heads[..3]
                    );
                }
                let next = &mut vertex[r][t + 1];
                next.min = next.min.max(least);
                next.max = next.max.min(greatest);
            }
        }
        let mut cell = Vec::with_capacity(nr);
        for (r, reservoir) in system.reservoirs.iter().enumerate() {
            let volume = &mut vertex[r];
            for t in (1..nt).rev() {
                let (next, by) = (volume[t + 1], change[r][t]);
                volume[t].min = volume[t].min.max((next.min - by.max).next_down());
                volume[t].max = volume[t].max.min((next.max - by.min).next_up());
            }
            for range in volume.iter() {
                if range.min > range.max {
                    let name = &reservoir.name;
                    return Err(Error::Infeasible(format!(
                        "no volume of {name} is reachable"
                    )));
                }
            }
            cell.push((0..nt).map(|t| during(r, t, volume)).collect());
        }
        Ok(Self {
            vertex,
            cell,
            free,
            inlet,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A lake at 100 m feeds a hub through `R = 0.02`. A tunnel with `R = 0.1`
    /// leads on to a tailwater at 20 m, where a river takes the water. A unit draws
    /// up to 30 m³/s from the hub, whose head then solves
    /// `√((100 − H) / 0.02) = √((H − 20) / 0.1) + q`.
    #[test]
    fn a_junction_that_feeds_a_river_has_the_heads_that_balance_its_water() {
        let case: crate::ScheduleCase = serde_json::from_value(serde_json::json!({
            "grid": [0., 1.],
            "prices": 50.,
            "system": {
                "reservoirs": [{
                    "name": "Lake", "initial_storage": 5e5, "water_value": 0.,
                    "storage": { "min": 0., "max": 1e6 },
                    "level": {
                        "kind": "polynomial", "elevation": 100., "slope": 0.,
                        "reference_volume": 0., "curvature": 0.
                    }
                }],
                "boundaries": [{ "name": "Tail", "head": 20. }, { "name": "Sea", "head": 0. }],
                "tunnels": [
                    { "name": "Feeder", "source": "Lake", "target": "Hub", "capacity": 100.,
                      "passage": [{ "kind": "loss", "factor": 0.02 }] },
                    { "name": "Outlet", "source": "Hub", "target": "Tail", "capacity": 100.,
                      "passage": [{ "kind": "loss", "factor": 0.1 }],
                      "discharge_river": "Reach" }
                ],
                "rivers": [{
                    "name": "Reach", "source": "Outfall", "target": "Sea", "capacity": 100.,
                    "transport": { "kind": "fixed", "delay": 0. }
                }],
                "plants": [{ "name": "Station", "source": "Hub", "target": "Sea" }],
                "units": [{
                    "name": "Unit", "plant": "Station",
                    "flow": { "min": 0., "max": 30. }, "power": { "min": 0., "max": 80. },
                    "head": { "min": 1., "max": 150. },
                    "efficiency": {
                        "kind": "quadratic", "peak": 0.9, "best_flow": 15.,
                        "flow_curvature": 0., "best_head": 0., "head_curvature": 0.
                    }
                }]
            }
        }))
        .unwrap();
        let problem = PreparedProblem::new(&case).unwrap();
        let topology = &problem.data.topology;
        let hub = topology.nodes.junction(0);
        let heads: Vec<_> = (0..topology.nodes.len())
            .map(|n| match n {
                0 => Bounds::new(100., 100.),
                n if n == hub => Bounds::new(0., 100.),
                n => [20., 0.].map(|h| Bounds::new(h, h))[n - hub - 1],
            })
            .collect();
        let range = junction_heads(&problem, hub, 0, &heads);
        let drawn = |h: f64| ((100. - h) / 0.02).sqrt() - ((h - 20.) / 0.1).sqrt();
        assert!(drawn(range.max).abs() < 1e-6, "{range:?}");
        assert!((drawn(range.min) - 30.).abs() < 1e-6, "{range:?}");
    }
}
