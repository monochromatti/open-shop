//! Bound-specific parts of the linear master: power envelopes over the
//! reachable heads, water-plan candidate commands and control extraction.

use super::{Search, curves, hydraulics};
use crate::{
    Bounds, Controls, Error, PreparedProblem, optimization::master::Master,
    reserves::ReserveVariables,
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

    pub(super) fn power_envelopes(
        &self,
        problem: &PreparedProblem<'_>,
        model: &'m Model,
        domains: &[Vec<Bounds>],
    ) -> Vec<Vec<Option<curves::Conversion>>> {
        let Self { flow, power, .. } = self;
        let flow_scale = self.flow_scale;
        let system = &problem.case().system;
        let (topology, operating, mesh) = (
            &problem.data.topology,
            &problem.data.operating,
            &problem.mesh,
        );
        let nu = system.units.len();
        let nt = mesh.dt.len();
        let mut conversion = vec![vec![None; nt]; nu];
        for (g, unit) in system.units.iter().enumerate() {
            let (a, b) = topology.unit_nodes[g];
            let power_scale = unit.power.max.max(1.);
            for (t, &j) in mesh.interval.iter().enumerate() {
                let limits = &operating.units[g][j];
                let head = problem.unit_head_from_nodes(g, j, domains[t][a], domains[t][b]);
                let q = flow[[g, t]];
                let p = power[[g, t]];
                let mut per_discharge =
                    crate::hydraulics::machine::power_per_discharge_bounds(unit, limits.flow, head);
                if let crate::Efficiency::Table(table) = &unit.efficiency
                    && unit.mode == crate::UnitMode::Generate
                {
                    let efficiency = table.efficiency_bounds(limits.flow, head);
                    let best = efficiency.max.clamp(unit.minimum_efficiency, 1.);
                    let max_electrical = unit
                        .generator_efficiency_curve
                        .as_ref()
                        .map_or(1., |c| c.values().iter().copied().fold(0., f64::max));
                    let line = curves::conversion(table, limits.flow, head, max_electrical);
                    per_discharge.max = (per_discharge.max * best).min(line.peak);
                    conversion[g][t] = Some(line);
                    let electrical = unit
                        .generator_efficiency_curve
                        .as_ref()
                        .map_or(1., |curve| {
                            curve.values().iter().copied().fold(1., f64::min)
                        });
                    per_discharge.min = (0.00981
                        * head.min.max(0.)
                        * efficiency.min.clamp(unit.minimum_efficiency, best)
                        * electrical)
                        .max(per_discharge.min);
                }
                constraint!(
                    model,
                    p >= q * (per_discharge.min * flow_scale / power_scale)
                );
                if per_discharge.max.is_finite() {
                    constraint!(
                        model,
                        p <= q * (per_discharge.max * flow_scale / power_scale)
                    );
                }
            }
        }
        conversion
    }

    /// The columns that hold commands, detached from the model.
    pub(super) fn command_columns(&self, problem: &PreparedProblem<'_>) -> CommandColumns {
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
            tunnel_opening: operating
                .tunnels
                .iter()
                .map(|row| row.iter().map(|cell| cell.positions[0].opening).collect())
                .collect(),
            classes: interchangeable_units(problem),
        }
    }

    /// Convert a master solution to commands held for each operating interval.
    pub(super) fn controls(
        &self,
        problem: &PreparedProblem<'_>,
        search: Search<'_>,
        result: &SolverResult,
        reserve: Option<ReserveVariables<'m>>,
        coupled_controls: Option<(
            hydraulics::CoupledNetwork<'m>,
            hydraulics::PressureVariables<'m>,
        )>,
    ) -> Result<Option<Controls>, Error> {
        let Some(best) = result.best() else {
            return Ok(None);
        };
        let Self {
            flow,
            on,
            withdrawal,
            ..
        } = self;
        let flow_scale = self.flow_scale;
        let system = &problem.case().system;
        let (operating, mesh, routing) = (&problem.data.operating, &problem.mesh, &problem.routing);
        let nc = problem.case().prices.len();
        let mut controls = match search {
            Search::Improve(schedule, _) => schedule.controls()?,
            Search::Bound(..) | Search::Tighten(..) => return Ok(None),
            Search::Cold => Controls {
                head_guess: None,
                reserve_capacity: None,
                commitment: vec![vec![false; nc]; system.units.len()],
                unit_flow: vec![vec![0.; nc]; system.units.len()],
                river_opening: problem
                    .data
                    .operating
                    .river_gate
                    .iter()
                    .map(|row| row.iter().map(|b| b.min).collect())
                    .collect(),
                tunnel_opening: problem
                    .data
                    .operating
                    .tunnels
                    .iter()
                    .map(|row| row.iter().map(|cell| cell.positions[0].opening).collect())
                    .collect(),
            },
        };
        // A partial solution may still supply a useful dual bound. A
        // missing primal value must never turn into a command to shut down.
        let read = |expr: Expr<'_>| best.value(expr.var_id()?).filter(|v| v.is_finite());
        for g in 0..system.units.len() {
            for j in 0..nc {
                let Some(on_value) = read(on[[g, j]].into()) else {
                    return Ok(None);
                };
                let state = on_value > 0.5;
                controls.commitment[g][j] = state;
                controls.unit_flow[g][j] = if state {
                    let limits = operating.units[g][j].flow;
                    let duration = mesh.duration[j];
                    let mut mean = 0.;
                    for t in mesh.cells[j].clone() {
                        let Some(q) = read(flow[[g, t]].into()) else {
                            return Ok(None);
                        };
                        mean += q * flow_scale * (mesh.dt[t] / duration);
                    }
                    mean.clamp(limits.min, limits.max)
                } else {
                    0.
                };
            }
        }
        if coupled_controls.is_none() {
            for (k, &r) in routing.outlets.iter().enumerate() {
                if !matches!(system.rivers[r].law, crate::RiverLaw::Controlled) {
                    continue;
                }
                for j in 0..nc {
                    let net = operating.river_capacity[r][j] - operating.river_inflow[r][j];
                    if net > 0. {
                        let gate = operating.river_gate[r][j];
                        let t = mesh.cells[j].start;
                        let Some(q) = read(withdrawal[[k, t]].into()) else {
                            return Ok(None);
                        };
                        controls.river_opening[r][j] =
                            (q * flow_scale / net).clamp(gate.min, gate.max);
                    }
                }
            }
        }
        if let Some((coupled, pressure)) = coupled_controls {
            let evaluate = |expr: Expr<'_>| {
                result
                    .value_of(expr)
                    .ok()
                    .flatten()
                    .filter(|v| v.is_finite())
            };
            let head = pressure
                .node
                .iter()
                .map(|row| row.iter().map(|&h| evaluate(h)).collect())
                .collect::<Option<Vec<Vec<_>>>>();
            if let Some(head) = head {
                controls.head_guess = Some(crate::HeadGuess {
                    grid: mesh.grid.clone(),
                    head,
                });
            }

            for (e, row) in coupled.tunnel_opening.iter().enumerate() {
                for (j, &expr) in row.iter().enumerate() {
                    let Some(value) = evaluate(expr) else {
                        return Ok(None);
                    };
                    controls.tunnel_opening[e][j] = operating.tunnels[e][j]
                        .positions
                        .iter()
                        .map(|gate| value.clamp(gate.range.min, gate.range.max))
                        .min_by(|a, b| (a - value).abs().total_cmp(&(b - value).abs()))
                        .unwrap();
                }
            }
            for (k, row) in coupled.outlet_opening.iter().enumerate() {
                let river = routing.outlets[k];
                for (j, &expr) in row.iter().enumerate() {
                    let Some(value) = evaluate(expr) else {
                        return Ok(None);
                    };
                    let bounds = operating.river_gate[river][j];
                    controls.river_opening[river][j] = value.clamp(bounds.min, bounds.max);
                }
            }
        }
        controls.reserve_capacity = reserve.map(|reserve| {
            crate::reserves::read_capacity(&reserve.ids(), |id| best.value(id).unwrap_or(f64::NAN))
        });
        Ok(Some(controls))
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
    tunnel_opening: Vec<Vec<f64>>,
    /// Interchangeable units, grouped by the pipe that feeds them.
    pub classes: Vec<Vec<Vec<usize>>>,
}

impl CommandColumns {
    /// Commands from a point of the master. The number of running units
    /// among interchangeable ones is rounded, not each unit: a continuous
    /// solution shares a fraction of the same start between all of them.
    pub fn controls(&self, x: impl Fn(VarId) -> f64) -> Controls {
        let nc = self.on.first().map_or(0, Vec::len);
        let mut commitment = vec![vec![false; nc]; self.on.len()];
        let mut unit_flow = vec![vec![0.; nc]; self.on.len()];
        for branches in &self.classes {
            // Spread running units over the pipes.
            let longest = branches.iter().map(Vec::len).max().unwrap_or(0);
            let class: Vec<usize> = (0..longest)
                .flat_map(|k| branches.iter().filter_map(move |b| b.get(k).copied()))
                .collect();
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
        Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment,
            unit_flow,
            river_opening,
            tunnel_opening: self.tunnel_opening.clone(),
        }
    }
}

/// Sets of units that can trade places in every interval without changing
/// feasibility or value: equal data and state, no rule that names one of
/// them or links its intervals, and equal pipes from one node. Units on the
/// same pipe form one group within the set.
fn interchangeable_units(problem: &PreparedProblem<'_>) -> Vec<Vec<Vec<usize>>> {
    let system = &problem.case().system;
    let topology = &problem.data.topology;
    let nr = system.reservoirs.len();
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
    let same_pipe = |a: Option<usize>, b: Option<usize>| match (a, b) {
        (None, None) => true,
        (Some(a), Some(b)) => {
            let mut other = system.tunnels[b].clone();
            other.name.clone_from(&system.tunnels[a].name);
            other.source.clone_from(&system.tunnels[a].source);
            other.target.clone_from(&system.tunnels[a].target);
            same(&system.tunnels[a], &other)
                && problem.data.operating.tunnels[a]
                    .iter()
                    .zip(&problem.data.operating.tunnels[b])
                    .all(|(x, y)| {
                        x.capacity == y.capacity && x.positions.len() == 1 && y.positions.len() == 1
                    })
        }
        _ => false,
    };
    let named = |name: &str| {
        problem.case().commitment.contains_key(name)
            || problem
                .case()
                .operations
                .iter()
                .any(|o| format!("{:?}", o.object).contains(&format!("{name:?}")))
    };
    let twins = |a: usize, b: usize| {
        let mut other = system.units[b].clone();
        other.name.clone_from(&system.units[a].name);
        other.plant.clone_from(&system.units[a].plant);
        same(&system.units[a], &other)
            && [a, b].iter().all(|&g| {
                topology.unit_commitment[g].is_empty()
                    && !named(&system.units[g].name)
                    && !named(&system.units[g].plant)
            })
    };
    // A plant at the end of its own pipe can trade places with another one
    // when both have the same units.
    let same_branch = |a: usize, b: usize| {
        let (na, nb) = (topology.unit_nodes[a].0, topology.unit_nodes[b].0);
        let (p, q) = (topology.unit_plants[a], topology.unit_plants[b]);
        if p == q {
            return true;
        }
        let mut other = system.plants[q].clone();
        other.name.clone_from(&system.plants[p].name);
        other.source.clone_from(&system.plants[p].source);
        let (left, right) = (&topology.incidence[na], &topology.incidence[nb]);
        same(&system.plants[p], &other)
            && root(a) == root(b)
            && pipe(na).is_some()
            && same_pipe(pipe(na), pipe(nb))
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

fn same<T: std::fmt::Debug>(a: &T, b: &T) -> bool {
    format!("{a:?}") == format!("{b:?}")
}
