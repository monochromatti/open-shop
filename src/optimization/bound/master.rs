//! Bound-specific parts of the linear master: power envelopes over the
//! reachable heads, water-plan candidate commands and control extraction.

use super::relaxation::StorageDomains;
use super::{
    curves,
    cuts::{Exclusion, Inequality},
    gates::{Gates, Position},
    program::Program,
};
use crate::hydraulics::physics::WATER_WEIGHT;
use crate::model::PreparedTunnel;
use crate::numerics::accuracy::PHYSICAL;
use crate::{
    Bounds, Controls, Error, Plant, PreparedProblem, Schedule, Tunnel, Unit,
    hydraulics::passage::{LossLaw, PreparedPassage},
    operation::limits::Place,
    optimization::{
        master::Master,
        start::{DiscreteControls, StartingPoint},
    },
    reserves::CapacityIds,
};
use oximo::prelude::*;
use std::sync::Arc;

impl<'m> Master<'m> {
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
            let [a, b] = topology.plant_of(g).ends;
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

    fn throttles(
        &self,
        problem: &PreparedProblem<'_>,
        gates: &Gates<'_>,
        energy_scale: f64,
    ) -> Vec<Throttle> {
        let mut result = Vec::new();
        for (e, steps) in gates.branches.iter().enumerate() {
            let tunnel = &problem.data.topology.tunnels[e];
            for (j, cell) in problem.mesh.cells.iter().enumerate() {
                for branch in &steps[cell.start] {
                    let law = match tunnel {
                        PreparedTunnel::Fall(fall) => {
                            let lake = problem.case().system.reservoirs.get(fall.source);
                            lake.map(|lake| {
                                let storage = self.storage[[fall.source, cell.start]];
                                GateLaw::Fall {
                                    storage: storage.var_id().unwrap(),
                                    range: lake.storage,
                                    level: lake.level.clone(),
                                    passage: fall.passage.clone(),
                                }
                            })
                        }
                        PreparedTunnel::Link(link) => {
                            let energy = branch.loss.zip(branch.entering);
                            energy.map(|(loss, (total, entering, datum))| GateLaw::Link {
                                loss,
                                total,
                                entering,
                                datum,
                                law: link.loss.clone(),
                            })
                        }
                    };
                    let p = gates.positions[e][j][branch.position].range;
                    if let (Some(flow), Some(law)) = (branch.flow.var_id(), law)
                        && p.min < p.max
                    {
                        result.push(Throttle {
                            tunnel: e,
                            interval: j,
                            position: branch.position,
                            flow,
                            law,
                            range: p,
                            flow_scale: self.flow_scale,
                            energy_scale,
                        });
                    }
                }
            }
        }
        result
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
        let nc = problem.case().intervals();
        let id = |e: Expr<'_>| e.var_id().unwrap();
        CommandColumns {
            intervals: nc,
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
            release: (self.withdrawal.iter().enumerate())
                .filter(|(_, row)| !row.is_empty())
                .flat_map(|(r, row)| {
                    (mesh.cells.iter().enumerate()).filter_map(move |(j, cells)| {
                        let net = operating.greatest_withdrawal(r, j);
                        (net > 0.).then(|| (r, j, id(row[cells.start].into()), net))
                    })
                })
                .collect(),
            flow_scale: self.flow_scale,
            rivers: system.rivers.len(),
            positions: gates.positions.clone(),
            throttles: self.throttles(problem, gates, energy_scale),
            river_on: river_on
                .iter()
                .map(|row| row.iter().map(|&e| id(e)).collect())
                .collect(),
            reserve,
            plants: system.units.iter().map(|u| u.plant.clone()).collect(),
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
        let electrical = unit.electrical_efficiency.range(unit.power);
        let peak = curves::peak_conversion(table, flow, head, electrical.max);
        bounds.max = (bounds.max * best).min(peak);
        bounds.min = (WATER_WEIGHT
            * head.min.max(0.)
            * efficiency.min.clamp(unit.minimum_efficiency, best)
            * electrical.min)
            .max(bounds.min);
    }
    bounds
}

/// Decisions to hold fixed and optional commands from which dispatch starts.
pub(crate) struct Candidate {
    pub plan: DiscreteControls,
    pub controls: Option<Controls>,
}

impl Candidate {
    /// The plan of a schedule, from its own commands.
    pub fn from_schedule(
        problem: &PreparedProblem<'_>,
        schedule: &Schedule,
    ) -> Result<Self, Error> {
        Ok(Self {
            plan: StartingPoint::from_schedule(problem, schedule)?.controls,
            controls: Some(schedule.controls()?),
        })
    }

    /// A candidate from adapted controls when reconstruction did not produce a
    /// trajectory. Dispatch starts directly from the discrete plan rather than
    /// repeating the failed reconstruction.
    pub fn from_controls(
        problem: &PreparedProblem<'_>,
        controls: &Controls,
    ) -> Result<Self, Error> {
        let gate_position = problem
            .data
            .operating
            .tunnels
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, v)| v.position_of(controls.tunnel_opening[e][t]))
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| Error::Model("controls contain an undeclared tunnel opening".into()))?;
        let operating = &problem.data.operating;
        let release: Vec<Vec<f64>> = (controls.river_withdrawal.iter())
            .zip(&operating.river_inflow)
            .map(|(withdrawal, inflow)| {
                let terms = withdrawal.iter().zip(inflow);
                terms.map(|(w, i)| w + i).collect()
            })
            .collect();
        let mut river_on = operating.rivers_on(&release);
        for (on, river) in river_on.iter_mut().zip(&operating.river_states) {
            for (on, forced) in on.iter_mut().zip(river.iter().flat_map(|r| &r.forced)) {
                *on = forced.unwrap_or(*on);
            }
        }
        let plan = DiscreteControls {
            unit_on: controls.commitment.clone(),
            gate_position,
            river_on,
        };
        Ok(Self {
            plan,
            controls: None,
        })
    }
}

/// Where the commands of a schedule are found in a solution of the master.
#[derive(Clone)]
pub(super) struct CommandColumns {
    pub on: Vec<Vec<VarId>>,
    intervals: usize,
    /// Weighted columns of the mean discharge by unit and interval.
    flow: Vec<Vec<Vec<(VarId, f64)>>>,
    range: Vec<Vec<Bounds>>,
    /// River, interval, column and greatest value of a commanded withdrawal.
    release: Vec<(usize, usize, VarId, f64)>,
    /// Discharge per unit of a withdrawal column, m³/s.
    flow_scale: f64,
    rivers: usize,
    /// Tunnel, interval, gate position.
    positions: Vec<Vec<Vec<Position>>>,
    throttles: Vec<Throttle>,
    river_on: Vec<Vec<VarId>>,
    reserve: Option<CapacityIds>,
    /// The plant of each unit.
    plants: Vec<String>,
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

/// The law of an adjustable gate, and where the heads at its ends are found.
#[derive(Clone)]
enum GateLaw {
    Link {
        /// Lost energy flux.
        loss: VarId,
        /// Flow of all positions.
        total: VarId,
        /// Energy flux of that flow at the source, above the datum.
        entering: VarId,
        datum: f64,
        law: LossLaw,
    },
    /// Storage of the reservoir from which water falls freely.
    Fall {
        storage: VarId,
        range: Bounds,
        level: crate::StorageCurve,
        passage: Arc<PreparedPassage>,
    },
}

/// An adjustable tunnel gate. Its opening follows from discharge and heads.
#[derive(Clone)]
struct Throttle {
    tunnel: usize,
    interval: usize,
    position: usize,
    flow: VarId,
    law: GateLaw,
    range: Bounds,
    flow_scale: f64,
    energy_scale: f64,
}

impl Throttle {
    fn opening(&self, x: impl Fn(VarId) -> f64) -> f64 {
        let flow = x(self.flow) * self.flow_scale;
        match &self.law {
            GateLaw::Link {
                loss,
                total,
                entering,
                datum,
                law,
            } => {
                let total = x(*total) * self.flow_scale;
                // Without discharge any opening holds.
                if flow.abs().min(total.abs()) < PHYSICAL * self.flow_scale {
                    return self.range.max;
                }
                // The energy Q (h_a − datum) enters, of which Q (h_a − h_b) is lost.
                let source = datum + x(*entering) * self.energy_scale / total;
                let target = source - x(*loss) * self.energy_scale / flow;
                law.opening(self.range, [source, target], flow)
            }
            GateLaw::Fall {
                storage,
                range,
                level,
                passage,
            } => {
                let volume = range.min + x(*storage) * (range.max - range.min);
                passage.fall_opening(self.range, level.trial_level(volume), flow)
            }
        }
    }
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

    /// Units that are best decided together: those of one plant, and
    /// interchangeable units of several.
    pub fn stations(&self) -> Vec<Vec<usize>> {
        let mut stations: Vec<Vec<usize>> = Vec::new();
        for branches in &self.classes {
            let mut station: Vec<usize> = branches.iter().flatten().copied().collect();
            let shares = |other: &Vec<usize>| {
                let mut pairs = other
                    .iter()
                    .flat_map(|a| branches.iter().flatten().map(move |b| (a, b)));
                pairs.any(|(&a, &b)| self.plants[a] == self.plants[b])
            };
            let joined = stations.extract_if(.., |other| shares(other));
            station.extend(joined.flatten());
            stations.push(station);
        }
        stations
    }

    /// The unit states of a plan, except of the units `free`. As many
    /// interchangeable units run as in the plan, the first ones.
    pub fn held(&self, plan: &DiscreteControls, free: &[usize]) -> Vec<(VarId, f64)> {
        let mut states = Vec::new();
        for branches in &self.classes {
            let class = spread(branches);
            if class.iter().any(|g| free.contains(g)) {
                continue;
            }
            for j in 0..self.intervals {
                let running = class.iter().filter(|&&g| plan.unit_on[g][j]).count();
                let units = class.iter().enumerate();
                states.extend(units.map(|(k, &g)| (self.on[g][j], f64::from(k < running))));
            }
        }
        states
    }

    /// Whether nothing is left to decide about some units.
    pub fn settled(&self, program: &Program, units: &[usize]) -> bool {
        let mut states = units.iter().flat_map(|&g| &self.on[g]);
        states.all(|&on| program.fixed(on))
    }

    /// The row `Σ_on x − Σ_off x ≤ |on| − 1` that every plan but this one obeys.
    pub fn another_plan(&self, plan: &DiscreteControls) -> Exclusion {
        let units = self.on.iter().zip(&plan.unit_on);
        let rivers = self.river_on.iter().zip(&plan.river_on);
        let states = units
            .chain(rivers)
            .flat_map(|(columns, on)| columns.iter().copied().zip(on.iter().copied()));
        let gates = self.positions.iter().zip(&plan.gate_position);
        let gates = gates
            .flat_map(|(cells, chosen)| cells.iter().zip(chosen))
            .flat_map(|(cell, &chosen)| {
                let columns = cell.iter().enumerate();
                columns.filter_map(move |(k, p)| Some((p.chosen?, k == chosen)))
            });
        let states: Vec<_> = states.chain(gates).collect();
        let on = states.iter().filter(|(_, on)| *on).count();
        Exclusion(Inequality {
            terms: states
                .into_iter()
                .map(|(v, on)| (v, if on { 1. } else { -1. }))
                .collect(),
            upper: on as f64 - 1.,
        })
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
        Candidate {
            plan,
            controls: Some(controls),
        }
    }

    /// The plan at a point where every decision is integral, with commands
    /// for exactly that plan.
    pub fn exact(&self, x: impl Fn(VarId) -> f64) -> Candidate {
        let (plan, mut controls) = (self.plan(&x), self.controls(&x));
        controls.commitment.clone_from(&plan.unit_on);
        Candidate {
            plan,
            controls: Some(controls),
        }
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
        let nc = self.intervals;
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
        let mut river_withdrawal = vec![vec![0.; nc]; self.rivers];
        for &(r, j, q, greatest) in &self.release {
            river_withdrawal[r][j] = (x(q) * self.flow_scale).clamp(0., greatest);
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
            river_withdrawal,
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

/// Every rule that names units or plants, as the names it contains. Ranges and
/// rates of one unit or plant are compared by their values instead.
fn naming_rules<'a>(problem: &'a PreparedProblem<'_>) -> Vec<Vec<&'a str>> {
    let case = problem.case();
    let names = |list: &'a [String]| list.iter().map(String::as_str).collect();
    let mut rules: Vec<Vec<&str>> = Vec::new();
    let limits = problem.data.operating.limits.iter();
    rules.extend(
        limits
            .filter(|l| l.place != Place::Narrowing)
            .map(|l| l.input.names()),
    );
    rules.extend(case.reserve_groups.iter().map(|g| names(&g.units)));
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
    let rules = naming_rules(problem);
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
        let n = topology.plant_of(g).ends[0];
        pipe(n)
            .and_then(|e| Some(topology.tunnels[e].link()?.across(n)))
            .unwrap_or(n)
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
            && problem.data.operating.units[a] == problem.data.operating.units[b]
            && [a, b]
                .iter()
                .all(|&g| problem.data.operating.unit_states[g].least_times.is_empty())
    };
    // A plant at the end of its own pipe can trade places with another one
    // when both have the same units.
    let same_branch = |a: usize, b: usize| {
        let (na, nb) = (topology.plant_of(a).ends[0], topology.plant_of(b).ends[0]);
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
        let (left, right) = (&topology.unit_incidence[na], &topology.unit_incidence[nb]);
        renamed == *first
            && problem.data.operating.plants[p] == problem.data.operating.plants[q]
            && root(a) == root(b)
            && pipe(na).is_some()
            && equal_pipes(pipe(na), pipe(nb))
            && problem.data.operating.plant_states[p]
                .least_times
                .is_empty()
            && problem.data.operating.plant_states[q]
                .least_times
                .is_empty()
            && left.len() == right.len()
            && left.len() == topology.plants[p].units.len()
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
