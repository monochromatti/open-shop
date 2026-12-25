//! Bound-specific parts of the linear master: power envelopes over the
//! reachable heads, water-plan candidate commands and control extraction.

use super::relaxation::StorageDomains;
use super::{
    curves,
    gates::{Gates, Position},
};
use crate::numerics::accuracy::PHYSICAL;
use crate::{
    Bounds, Controls, Error, Object, Plant, PreparedProblem, Schedule, ScheduleCase, SoftTarget,
    Tunnel, Unit,
    operation::data::opening_at,
    optimization::{
        master::Master,
        start::{DiscreteControls, StartingPoint},
    },
    reserves::CapacityIds,
};
use oximo::prelude::*;

impl<'m> Master<'m> {
    /// Tie only outfall commands, and only within the current candidate blocks.
    pub(super) fn candidate_controls(
        &self,
        problem: &PreparedProblem<'_>,
        model: &Model,
        cuts: &[usize],
        warm: Option<&Controls>,
    ) -> Result<(), Error> {
        let nc = problem.mesh.cells.len();
        for (g, outfall) in problem.data.topology.unit_outfalls.iter().enumerate() {
            if outfall.is_some() {
                for w in cuts.windows(2) {
                    let first = w[0];
                    for j in first + 1..w[1] {
                        constraint!(model, self.on[[g, j]] == self.on[[g, first]]);
                        constraint!(
                            model,
                            self.flow[[g, problem.mesh.cells[j].start]]
                                == self.flow[[g, problem.mesh.cells[first].start]]
                        );
                    }
                }
            }
            if let Some(warm) = warm {
                for j in 0..nc {
                    model.set_initial(self.on[[g, j]], f64::from(warm.commitment[g][j]))?;
                    for t in problem.mesh.cells[j].clone() {
                        model.set_initial(
                            self.flow[[g, t]],
                            warm.unit_flow[g][j] / self.flow_scale,
                        )?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Linear limits on electrical power from the ranges of head.
    ///
    /// ```text
    ///   a q ≤ P ≤ b q       a, b over the heads of the whole step
    ///   a₀ q ≤ P_max on     a₀ over the heads at one end of the step
    /// ```
    ///
    /// `P` is a mean over the step, but the limit holds at every instant. At
    /// the ends the volume ranges are narrowest: the first is known exactly.
    pub(super) fn power_envelopes(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &[Vec<Bounds>],
        storage: &StorageDomains,
    ) {
        let Self {
            on, flow, power, ..
        } = self;
        let flow_scale = self.flow_scale;
        let system = &problem.case().system;
        let (topology, operating, mesh) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
        );
        for (g, unit) in system.units.iter().enumerate() {
            let (a, b) = topology.unit_nodes[g];
            let power_scale = unit.power.max.max(1.);
            for (t, &j) in mesh.interval.iter().enumerate() {
                let limits = &operating.units[g][j];
                let head = problem.unit_head_from_nodes(g, j, domains[t][a], domains[t][b]);
                let q = flow[[g, t]];
                let p = power[[g, t]];
                let conversion = conversion_bounds(unit, limits.flow, head);
                constraint!(model, p >= q * (conversion.min * flow_scale / power_scale));
                if conversion.max.is_finite() {
                    constraint!(model, p <= q * (conversion.max * flow_scale / power_scale));
                }
                // A pump's discharge is a mean over the step as well.
                if unit.mode != crate::UnitMode::Generate {
                    continue;
                }
                for end in [t, t + 1] {
                    let level = |n: usize| {
                        system.reservoirs.get(n).map_or(domains[t][n], |r| {
                            let volume = storage.vertex[n][end];
                            Bounds::new(
                                r.level.trial_level(volume.min),
                                r.level.trial_level(volume.max),
                            )
                        })
                    };
                    let head = problem.unit_head_from_nodes(g, j, level(a), level(b));
                    let least = conversion_bounds(unit, limits.flow, head).min;
                    if least * limits.flow.max > limits.power.max && limits.power.max > 0. {
                        constraint!(
                            model,
                            q * (least * flow_scale / limits.power.max) <= on[[g, j]]
                        );
                    }
                }
            }
        }
    }

    /// The columns that hold commands, detached from the model. With
    /// `interchange`, equal units are decided together.
    pub(super) fn command_columns(
        &self,
        problem: &PreparedProblem<'_>,
        gates: &Gates<'_>,
        energy_scale: f64,
        river_on: &[Vec<Expr<'_>>],
        reserve: Option<CapacityIds>,
        interchange: bool,
    ) -> CommandColumns {
        let system = &problem.case().system;
        let (operating, mesh) = (&problem.data.operating, &problem.mesh);
        let nc = problem.case().prices.len();
        let id = |e: Expr<'_>| e.var_id().unwrap();
        CommandColumns {
            on: (0..system.units.len())
                .map(|g| (0..nc).map(|j| id(self.on[[g, j]].into())).collect())
                .collect(),
            flow: (0..system.units.len())
                .map(|g| {
                    mesh.cells
                        .iter()
                        .map(|cell| {
                            let duration: f64 = cell.clone().map(|t| mesh.dt[t]).sum();
                            cell.clone()
                                .map(|t| {
                                    let weight = self.flow_scale * mesh.dt[t] / duration;
                                    (id(self.flow[[g, t]].into()), weight)
                                })
                                .collect()
                        })
                        .collect()
                })
                .collect(),
            range: operating
                .units
                .iter()
                .map(|row| row.iter().map(|limits| limits.flow).collect())
                .collect(),
            release: problem
                .routing
                .outlets
                .iter()
                .enumerate()
                .filter(|(_, r)| matches!(system.rivers[**r].law, crate::RiverLaw::Controlled))
                .flat_map(|(k, &r)| {
                    (0..nc).filter_map(move |j| {
                        let net = operating.river_capacity[r][j] - operating.river_inflow[r][j];
                        (net > 0.).then(|| {
                            let q = id(self.withdrawal[[k, mesh.cells[j].start]].into());
                            (r, j, q, self.flow_scale / net)
                        })
                    })
                })
                .collect(),
            gate: operating.river_gate.clone(),
            outlets: problem
                .routing
                .outlets
                .iter()
                .enumerate()
                .filter(|&(_, &r)| {
                    use crate::RiverLaw::{GatedLevel, Level, Orifice};
                    matches!(
                        system.rivers[r].law,
                        Orifice { .. } | Level { .. } | GatedLevel { .. }
                    )
                })
                .map(|(k, &r)| {
                    let river = &system.rivers[r];
                    let source = system
                        .reservoirs
                        .iter()
                        .position(|v| v.name == river.source)
                        .unwrap();
                    Outlet {
                        river: r,
                        law: river.law.clone(),
                        level: system.reservoirs[source].level.clone(),
                        storage: system.reservoirs[source].storage,
                        steps: mesh
                            .cells
                            .iter()
                            .map(|cell| {
                                let t = cell.start;
                                (
                                    id(self.withdrawal[[k, t]].into()),
                                    id(self.storage[[source, t]].into()),
                                )
                            })
                            .collect(),
                        flow_scale: self.flow_scale,
                    }
                })
                .collect(),
            positions: gates.positions.clone(),
            throttles: throttles(problem, gates, self.flow_scale, energy_scale),
            river_on: river_on
                .iter()
                .map(|row| row.iter().map(|&e| id(e)).collect())
                .collect(),
            reserve,
            classes: if interchange {
                interchangeable_units(problem)
            } else {
                (0..system.units.len()).map(|g| vec![vec![g]]).collect()
            },
        }
    }
}

/// Range of electrical power per unit of discharge.
fn conversion_bounds(unit: &crate::Unit, flow: Bounds, head: Bounds) -> Bounds {
    let mut bounds = crate::hydraulics::machine::power_per_discharge_bounds(unit, flow, head);
    if let crate::Efficiency::Table(table) = &unit.efficiency
        && unit.mode == crate::UnitMode::Generate
    {
        let efficiency = table.efficiency_bounds(flow, head);
        let best = efficiency.max.clamp(unit.minimum_efficiency, 1.);
        let electrical = unit.generator_efficiency_curve.as_ref();
        let (least, most) = electrical.map_or((1., 1.), |c| {
            let values = c.values().iter().copied();
            (values.clone().fold(1., f64::min), values.fold(0., f64::max))
        });
        let peak = curves::peak_conversion(table, flow, head, most);
        bounds.max = (bounds.max * best).min(peak);
        bounds.min = (0.00981
            * head.min.max(0.)
            * efficiency.min.clamp(unit.minimum_efficiency, best)
            * least)
            .max(bounds.min);
    }
    bounds
}

/// Decisions to hold fixed and the commands from which dispatch starts.
pub(crate) struct Candidate {
    pub plan: DiscreteControls,
    pub controls: Controls,
}

impl Candidate {
    /// The plan of a schedule, from its own commands.
    pub fn from_schedule(
        problem: &PreparedProblem<'_>,
        schedule: &Schedule,
    ) -> Result<Self, Error> {
        Ok(Self {
            plan: StartingPoint::from_schedule(problem, schedule)?.controls,
            controls: schedule.controls()?,
        })
    }
}

/// Where the commands of a schedule are found in a solution of the master.
#[derive(Clone)]
pub(super) struct CommandColumns {
    pub on: Vec<Vec<VarId>>,
    /// Weighted columns of the mean discharge by unit and interval.
    flow: Vec<Vec<Vec<(VarId, f64)>>>,
    range: Vec<Vec<Bounds>>,
    /// River, interval, withdrawal column and gate opening per unit of it.
    release: Vec<(usize, usize, VarId, f64)>,
    gate: Vec<Vec<Bounds>>,
    outlets: Vec<Outlet>,
    /// Tunnel, interval, gate position.
    positions: Vec<Vec<Vec<Position>>>,
    throttles: Vec<Throttle>,
    river_on: Vec<Vec<VarId>>,
    reserve: Option<CapacityIds>,
    /// Interchangeable units, grouped by the pipe that feeds them.
    pub classes: Vec<Vec<Vec<usize>>>,
}

/// Columns of which a whole number is one: interchangeable units in one
/// interval, or a single state or gate position.
pub(super) struct Alternatives {
    pub columns: Vec<VarId>,
}

impl Alternatives {
    /// The nearest whole values and the distance of their sum. Among
    /// interchangeable units the first ones run.
    pub fn nearest(&self, x: impl Fn(VarId) -> f64) -> (Vec<(VarId, f64)>, f64) {
        let sum: f64 = self.columns.iter().map(|&v| x(v)).sum();
        let count = (sum + 0.5).floor();
        let values = self.columns.iter().enumerate();
        (
            values
                .map(|(k, &v)| (v, if (k as f64) < count { 1. } else { 0. }))
                .collect(),
            (sum - count).abs(),
        )
    }
}

/// Members of a set of interchangeable units, spread over the pipes.
fn spread(branches: &[Vec<usize>]) -> Vec<usize> {
    let longest = branches.iter().map(Vec::len).max().unwrap_or(0);
    (0..longest)
        .flat_map(|k| branches.iter().filter_map(move |b| b.get(k).copied()))
        .collect()
}

/// A gated outlet whose discharge depends on the reservoir level.
#[derive(Clone)]
struct Outlet {
    river: usize,
    law: crate::RiverLaw,
    level: crate::StorageCurve,
    storage: Bounds,
    /// Withdrawal and storage columns at the start of each interval.
    steps: Vec<(VarId, VarId)>,
    flow_scale: f64,
}

impl Outlet {
    /// Opening that releases the discharge of the master at its level. Every
    /// law increases with the opening, so bisection encloses it.
    fn opening(&self, j: usize, gate: Bounds, x: impl Fn(VarId) -> f64) -> f64 {
        let (withdrawal, storage) = self.steps[j];
        let target = x(withdrawal) * self.flow_scale;
        let volume = self.storage.min + x(storage) * (self.storage.max - self.storage.min);
        let head = self.level.trial_level(volume);
        let flow = |a| self.law.trial_outlet_flow(head, a, 0., 0.);
        let (mut low, mut high) = (gate.min, gate.max);
        for _ in 0..40 {
            let middle = 0.5 * (low + high);
            if flow(middle) < target {
                low = middle;
            } else {
                high = middle;
            }
        }
        0.5 * (low + high)
    }
}

/// An adjustable tunnel gate. Its opening follows from discharge and loss.
#[derive(Clone)]
struct Throttle {
    tunnel: usize,
    interval: usize,
    position: usize,
    flow: VarId,
    loss: VarId,
    law: std::sync::Arc<crate::Tunnel>,
    range: Bounds,
    flow_scale: f64,
    energy_scale: f64,
}

impl Throttle {
    fn opening(&self, x: impl Fn(VarId) -> f64) -> f64 {
        let flow = (x(self.flow) * self.flow_scale).abs();
        // Without discharge any opening holds.
        if flow < PHYSICAL * self.flow_scale {
            return self.range.max;
        }
        // loss = Q (h_a − h_b) = R(b) |Q|³
        let resistance = x(self.loss) * self.energy_scale / flow.powi(3);
        opening_at(&self.law, self.range, resistance)
    }
}

fn throttles(
    problem: &PreparedProblem<'_>,
    gates: &Gates<'_>,
    flow_scale: f64,
    energy_scale: f64,
) -> Vec<Throttle> {
    let mut result = Vec::new();
    for (e, steps) in gates.branches.iter().enumerate() {
        let law = std::sync::Arc::new(problem.case().system.tunnels[e].clone());
        for (j, cell) in problem.mesh.cells.iter().enumerate() {
            for branch in &steps[cell.start] {
                let p = gates.positions[e][j][branch.position].range;
                if let (Some(flow), Some(loss)) = (branch.flow.var_id(), branch.loss)
                    && p.min < p.max
                {
                    result.push(Throttle {
                        tunnel: e,
                        interval: j,
                        position: branch.position,
                        flow,
                        loss,
                        law: std::sync::Arc::clone(&law),
                        range: p,
                        flow_scale,
                        energy_scale,
                    });
                }
            }
        }
    }
    result
}

impl CommandColumns {
    /// Every decision that a plan fixes.
    pub fn decisions(&self) -> impl Iterator<Item = VarId> + '_ {
        let positions = self.positions.iter().flatten().flatten();
        self.on
            .iter()
            .flatten()
            .copied()
            .chain(positions.filter_map(|p| p.chosen))
            .chain(self.river_on.iter().flatten().copied())
    }

    /// Every decision with the columns that express it.
    pub fn alternatives(&self) -> impl Iterator<Item = Alternatives> + '_ {
        let units = self.classes.iter().flat_map(move |branches| {
            let class = spread(branches);
            (0..self.on[class[0]].len())
                .map(move |j| class.iter().map(|&g| self.on[g][j]).collect())
        });
        // Each position is open or not. The sum over one gate is fixed.
        let positions = self.positions.iter().flatten().flatten();
        let single = positions
            .filter_map(|p| p.chosen)
            .chain(self.river_on.iter().flatten().copied());
        units
            .chain(single.map(|v| vec![v]))
            .map(|columns| Alternatives { columns })
    }

    /// The plan at a point where every decision is integral.
    pub fn plan(&self, x: impl Fn(VarId) -> f64) -> DiscreteControls {
        let states = |rows: &[Vec<VarId>]| {
            rows.iter()
                .map(|row| row.iter().map(|&v| x(v) > 0.5).collect())
                .collect()
        };
        DiscreteControls {
            unit_on: states(&self.on),
            gate_position: self
                .positions
                .iter()
                .map(|row| row.iter().map(|cell| likeliest(cell, &x)).collect())
                .collect(),
            river_on: states(&self.river_on),
        }
    }

    /// Decisions and commands nearest to a point of the master.
    pub fn candidate(&self, x: impl Fn(VarId) -> f64) -> Candidate {
        let controls = self.controls(&x);
        let mut plan = self.plan(x);
        plan.unit_on.clone_from(&controls.commitment);
        Candidate { plan, controls }
    }

    /// The plan at a point where every decision is integral, with commands
    /// for exactly that plan.
    pub fn exact(&self, x: impl Fn(VarId) -> f64) -> Candidate {
        let (plan, mut controls) = (self.plan(&x), self.controls(&x));
        controls.commitment.clone_from(&plan.unit_on);
        Candidate { plan, controls }
    }

    /// Commands with exactly the flows of a point of the master, which balance
    /// the water. A unit can then run below its least flow.
    pub fn unrounded(&self, x: impl Fn(VarId) -> f64) -> Controls {
        let mut controls = self.controls(&x);
        for (g, row) in self.flow.iter().enumerate() {
            for (j, terms) in row.iter().enumerate() {
                let flow = terms.iter().map(|&(v, a)| x(v) * a).sum::<f64>().max(0.);
                controls.unit_flow[g][j] = flow;
                controls.commitment[g][j] = flow > 0.;
            }
        }
        controls
    }

    /// Commands from a point of the master. The number of running units
    /// among interchangeable ones is rounded, not each unit: a continuous
    /// solution shares a fraction of the same start between all of them.
    fn controls(&self, x: impl Fn(VarId) -> f64) -> Controls {
        let nc = self.on.first().map_or(0, Vec::len);
        let mut commitment = vec![vec![false; nc]; self.on.len()];
        let mut unit_flow = vec![vec![0.; nc]; self.on.len()];
        for branches in &self.classes {
            let class = spread(branches);
            for j in 0..nc {
                let running: f64 = class.iter().map(|&g| x(self.on[g][j])).sum();
                let count = ((running + 0.5) as usize).min(class.len());
                let total: f64 = class
                    .iter()
                    .flat_map(|&g| &self.flow[g][j])
                    .map(|&(v, a)| x(v) * a)
                    .sum();
                for &g in &class[..count] {
                    let limits = self.range[g][j];
                    commitment[g][j] = true;
                    unit_flow[g][j] = (total / count as f64).clamp(limits.min, limits.max);
                }
            }
        }
        let mut river_opening: Vec<Vec<f64>> = self
            .gate
            .iter()
            .map(|row| row.iter().map(|b| b.min).collect())
            .collect();
        for &(r, j, q, a) in &self.release {
            river_opening[r][j] = (x(q) * a).clamp(self.gate[r][j].min, self.gate[r][j].max);
        }
        for outlet in &self.outlets {
            let r = outlet.river;
            for (j, opening) in river_opening[r].iter_mut().enumerate() {
                *opening = outlet.opening(j, self.gate[r][j], &x);
            }
        }
        let mut tunnel_opening: Vec<Vec<f64>> = self
            .positions
            .iter()
            .map(|row| {
                row.iter()
                    .map(|cell| {
                        // The widest opening of an adjustable position.
                        cell[likeliest(cell, &x)].range.max
                    })
                    .collect()
            })
            .collect();
        for gate in &self.throttles {
            if likeliest(&self.positions[gate.tunnel][gate.interval], &x) == gate.position {
                tunnel_opening[gate.tunnel][gate.interval] = gate.opening(&x);
            }
        }
        Controls {
            head_guess: None,
            reserve_capacity: self
                .reserve
                .as_ref()
                .map(|ids| crate::reserves::read_capacity(ids, &x)),
            commitment,
            unit_flow,
            river_opening,
            tunnel_opening,
        }
    }
}

/// The gate position with the largest weight.
fn likeliest(cell: &[Position], x: impl Fn(VarId) -> f64) -> usize {
    let weight = |k: usize| cell[k].chosen.map_or(1., &x);
    (0..cell.len())
        .max_by(|&a, &b| weight(a).total_cmp(&weight(b)))
        .unwrap()
}

/// Every rule of the case that names units or plants, as the names it contains.
fn naming_rules<'a>(case: &'a ScheduleCase) -> Vec<Vec<&'a str>> {
    let names = |list: &'a [String]| list.iter().map(String::as_str).collect();
    let mut rules: Vec<Vec<&str>> = Vec::new();
    rules.extend(case.commitment.keys().map(|unit| vec![unit.as_str()]));
    rules.extend(case.operations.iter().filter_map(|o| match &o.object {
        Object::Unit(name) | Object::Plant(name) => Some(vec![name.as_str()]),
        _ => None,
    }));
    rules.extend(
        case.soft_constraints
            .iter()
            .filter_map(|c| match &c.target {
                SoftTarget::UnitPower { unit: name, .. }
                | SoftTarget::UnitDischarge { unit: name, .. }
                | SoftTarget::PlantPower { plant: name, .. }
                | SoftTarget::PlantDischarge { plant: name, .. } => Some(vec![name.as_str()]),
                _ => None,
            }),
    );
    rules.extend(case.reserve_groups.iter().map(|g| names(&g.units)));
    rules.extend(case.flow_requirements.iter().map(|f| names(&f.units)));
    let exclusions = case.system.commitment_exclusions.iter();
    rules.extend(exclusions.flat_map(|x| x.groups.iter().map(|g| names(g))));
    rules
}

/// Sets of units that can trade places in every interval without changing
/// feasibility or value: equal data and state, no rule that names only one of
/// them or links its intervals, and equal pipes from one node. Units on the
/// same pipe form one group within the set.
fn interchangeable_units(problem: &PreparedProblem<'_>) -> Vec<Vec<Vec<usize>>> {
    let system = &problem.case().system;
    let topology = &problem.data.topology;
    let nr = system.reservoirs.len();
    let rules = naming_rules(problem.case());
    let treated_alike = |a: &str, b: &str| rules.iter().all(|r| r.contains(&a) == r.contains(&b));
    // The single pipe that feeds a junction with no other connection.
    let pipe = |n: usize| {
        let feeds = topology.tunnel_incidence.get(n)?;
        match feeds.as_slice() {
            [(e, _)] if n >= nr => Some(*e),
            _ => None,
        }
    };
    let root = |g: usize| {
        let n = topology.unit_nodes[g].0;
        pipe(n).map_or(n, |e| {
            let (a, b) = topology.tunnel_nodes[e];
            if a == n { b } else { a }
        })
    };
    let equal_pipes = |a: Option<usize>, b: Option<usize>| {
        let (Some(a), Some(b)) = (a, b) else {
            return a == b;
        };
        let (first, second) = (&system.tunnels[a], &system.tunnels[b]);
        let renamed = Tunnel {
            name: first.name.clone(),
            source: first.source.clone(),
            target: first.target.clone(),
            ..second.clone()
        };
        let limits = &problem.data.operating.tunnels;
        renamed == *first
            && limits[a].iter().zip(&limits[b]).all(|(x, y)| {
                x.capacity == y.capacity && x.positions.len() == 1 && y.positions.len() == 1
            })
    };
    let twins = |a: usize, b: usize| {
        let (first, second) = (&system.units[a], &system.units[b]);
        let renamed = Unit {
            name: first.name.clone(),
            plant: first.plant.clone(),
            ..second.clone()
        };
        renamed == *first
            && treated_alike(&first.name, &second.name)
            && treated_alike(&first.plant, &second.plant)
            && [a, b]
                .iter()
                .all(|&g| topology.unit_commitment[g].is_empty())
    };
    // A plant at the end of its own pipe can trade places with another one
    // when both have the same units.
    let same_branch = |a: usize, b: usize| {
        let (na, nb) = (topology.unit_nodes[a].0, topology.unit_nodes[b].0);
        let (p, q) = (topology.unit_plants[a], topology.unit_plants[b]);
        if p == q {
            return true;
        }
        let (first, second) = (&system.plants[p], &system.plants[q]);
        let renamed = Plant {
            name: first.name.clone(),
            source: first.source.clone(),
            ..second.clone()
        };
        let (left, right) = (&topology.incidence[na], &topology.incidence[nb]);
        renamed == *first
            && root(a) == root(b)
            && pipe(na).is_some()
            && equal_pipes(pipe(na), pipe(nb))
            && topology.plant_commitment[p].is_empty()
            && topology.plant_commitment[q].is_empty()
            && left.len() == right.len()
            && left.len() == topology.plant_units[p].len()
            && left
                .iter()
                .chain(right)
                .all(|&(g, sign)| sign < 0. && twins(a, g))
    };
    let mut classes: Vec<Vec<Vec<usize>>> = Vec::new();
    for g in 0..system.units.len() {
        let Some(class) = classes
            .iter_mut()
            .find(|c| twins(c[0][0], g) && same_branch(c[0][0], g))
        else {
            classes.push(vec![vec![g]]);
            continue;
        };
        let plant = topology.unit_plants[g];
        match class
            .iter_mut()
            .find(|branch| topology.unit_plants[branch[0]] == plant)
        {
            Some(branch) => branch.push(g),
            None => class.push(vec![g]),
        }
    }
    classes
}
