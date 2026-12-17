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
