//! Discrete decisions and the trajectory from which nonlinear dispatch starts.

use crate::{Error, Schedule};

/// Decisions dispatch holds fixed.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct DiscreteControls {
    pub unit_on: Vec<Vec<bool>>,
    pub gate_position: Vec<Vec<usize>>,
    /// Only reaches with a positive on-state minimum, in prepared domain order.
    pub river_on: Vec<Vec<bool>>,
}
/// A trajectory from which dispatch starts, on explicit time partitions.
#[derive(Clone)]
pub(crate) struct StartingPoint {
    pub grid: Vec<f64>,
    pub time: crate::ScheduleTime,
    pub transport_substeps: usize,
    pub controls: DiscreteControls,
    pub storage: Vec<Vec<f64>>,
    pub flow: Vec<Vec<f64>>,
    pub tunnel_flow: Vec<Vec<f64>>,
    pub river_withdrawal: Vec<Vec<f64>>,
    pub river_opening: Vec<Vec<f64>>,
    /// Tunnel by operating interval.
    pub tunnel_opening: Vec<Vec<f64>>,
    pub head: Vec<Vec<f64>>,
    pub reserve_capacity: Option<crate::ReserveCapacity>,
}

impl StartingPoint {
    /// Bounded physical control guesses for reconstruction. This initializes a
    /// nonlinear solve; acceptance still checks the original physical limits.
    pub fn physical_controls(
        &self,
        p: &crate::PreparedProblem<'_>,
    ) -> Result<crate::Controls, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let target = TimeDiscretization::new(&p.case().grid, &self.grid)?;
        let mesh = |grid: &[f64]| TimeDiscretization::new(&p.case().grid, grid);
        let flow = self
            .flow
            .iter()
            .enumerate()
            .map(|(g, row)| mesh(self.time.unit_flow(g))?.mean_row(row, 0.))
            .collect::<Result<Vec<_>, _>>()?;
        let opening = self
            .river_opening
            .iter()
            .enumerate()
            .map(|(e, row)| mesh(self.time.river_withdrawal(e))?.mean_row(row, 0.))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(crate::Controls {
            reserve_capacity: self.reserve_capacity.clone(),
            head_guess: Some(crate::HeadGuess {
                grid: self.grid.clone(),
                head: self
                    .head
                    .iter()
                    .enumerate()
                    .map(|(n, row)| mesh(self.time.node(n))?.project_rates(row, &target))
                    .collect::<Result<Vec<_>, _>>()?,
            }),
            commitment: self.controls.unit_on.clone(),
            unit_flow: flow
                .iter()
                .enumerate()
                .map(|(g, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, &q)| {
                            if self.controls.unit_on[g][t] {
                                let limits = p.data.operating.units[g][t].flow;
                                q.clamp(limits.min, limits.max)
                            } else {
                                0.
                            }
                        })
                        .collect()
                })
                .collect(),
            river_opening: opening
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, &a)| {
                            let limits = p.data.operating.river_gate[e][t];
                            a.clamp(limits.min, limits.max)
                        })
                        .collect()
                })
                .collect(),
            tunnel_opening: p
                .data
                .operating
                .tunnels
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, interval)| {
                            let range = interval.positions[self.controls.gate_position[e][t]].range;
                            self.tunnel_opening[e][t].clamp(range.min, range.max)
                        })
                        .collect()
                })
                .collect(),
        })
    }
    pub fn from_schedule(
        problem: &crate::PreparedProblem<'_>,
        result: &Schedule,
    ) -> Result<Self, Error> {
        let physical_controls = result.controls()?;
        let release = result
            .river_release
            .iter()
            .enumerate()
            .map(|(e, row)| {
                crate::numerics::time_grid::TimeDiscretization::new(
                    &problem.case().grid,
                    result.time.river_arrival(e),
                )?
                .mean_row(row, 0.)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let gate_position = problem
            .data
            .operating
            .tunnels
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, v)| v.position_of(physical_controls.tunnel_opening[e][t]))
                    .collect::<Option<Vec<_>>>()
            })
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| Error::Model("result contains an undeclared tunnel opening".into()))?;
        Ok(Self {
            controls: DiscreteControls {
                unit_on: physical_controls.commitment,
                gate_position,
                river_on: problem
                    .observations
                    .domains
                    .iter()
                    .map(|d| {
                        release[d.river]
                            .iter()
                            .map(|&q| problem.case().system.rivers[d.river].flow_on(q))
                            .collect()
                    })
                    .collect(),
            },
            grid: result.grid.clone(),
            time: result.time.clone(),
            transport_substeps: result.transport_substeps,
            storage: result.storage.clone(),
            flow: result.unit_flow.clone(),
            tunnel_flow: result.tunnel_flow.clone(),
            river_withdrawal: result.river_withdrawal.clone(),
            river_opening: result.river_opening.clone(),
            tunnel_opening: physical_controls.tunnel_opening,
            head: result.head.clone(),
            reserve_capacity: physical_controls.reserve_capacity,
        })
    }
    /// Transfer a starting trajectory onto the desired time partitions.
    /// Rate projection preserves volume and state interpolation retains common vertices.
    pub fn on_time(&self, grid: &[f64], time: &crate::ScheduleTime) -> Result<Self, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let mesh = |g: &[f64]| TimeDiscretization::new(g, g);
        let project = |row: &[f64], source: &[f64], target: &[f64]| {
            mesh(source)?.project_rates(row, &mesh(target)?)
        };
        Ok(Self {
            grid: grid.to_vec(),
            time: time.clone(),
            transport_substeps: self.transport_substeps,
            controls: self.controls.clone(),
            tunnel_opening: self.tunnel_opening.clone(),
            storage: self
                .storage
                .iter()
                .enumerate()
                .map(|(r, row)| mesh(self.time.node(r))?.project_states(row, &mesh(time.node(r))?))
                .collect::<Result<Vec<_>, _>>()?,
            flow: self
                .flow
                .iter()
                .enumerate()
                .map(|(g, row)| project(row, self.time.unit_flow(g), time.unit_flow(g)))
                .collect::<Result<Vec<_>, _>>()?,
            tunnel_flow: self
                .tunnel_flow
                .iter()
                .enumerate()
                .map(|(e, row)| project(row, self.time.tunnel(e), time.tunnel(e)))
                .collect::<Result<Vec<_>, _>>()?,
            river_withdrawal: self
                .river_withdrawal
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    project(row, self.time.river_withdrawal(e), time.river_withdrawal(e))
                })
                .collect::<Result<Vec<_>, _>>()?,
            river_opening: self
                .river_opening
                .iter()
                .enumerate()
                .map(|(e, row)| {
                    project(row, self.time.river_withdrawal(e), time.river_withdrawal(e))
                })
                .collect::<Result<Vec<_>, _>>()?,
            head: self
                .head
                .iter()
                .enumerate()
                .map(|(n, row)| project(row, self.time.node(n), time.node(n)))
                .collect::<Result<Vec<_>, _>>()?,
            reserve_capacity: self.reserve_capacity.clone(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, HydroSystem, PreparedProblem, Reservoir, ScheduleCase, StorageCurve};

    #[test]
    fn a_starting_point_keeps_the_openings_of_adjustable_gates() {
        let lake = |name: &str, elevation: f64| Reservoir {
            name: name.into(),
            storage: Bounds::new(0., 1e6),
            initial_storage: 5e5,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation,
                slope: 0.,
                curvature: 0.,
            },
            water_value: 0.,
            operation: Default::default(),
        };
        let mut tunnel = crate::Tunnel::new("Link", "Upper", "Lower", 10., 5.);
        tunnel.continuous_opening = Some(Bounds::new(0.2, 1.));
        let case = ScheduleCase {
            system: HydroSystem {
                reservoirs: vec![lake("Upper", 100.), lake("Lower", 20.)],
                tunnels: vec![tunnel],
                ..Default::default()
            },
            grid: vec![0., 1., 2.],
            prices: vec![0.; 2],
            transport_substeps: 1,
            terminal_values: vec![],
            soft_constraints: vec![],
            reserve_groups: vec![],
            flow_requirements: vec![],
            operations: vec![],
            inflows: Default::default(),
            commitment: Default::default(),
        };
        let problem = PreparedProblem::new(&case).unwrap();
        let opening = vec![vec![0.3, 0.75]];
        let controls = crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![],
            unit_flow: vec![],
            river_opening: vec![],
            tunnel_opening: opening.clone(),
        };
        let schedule = problem.reconstruct(&controls).unwrap();
        let start = StartingPoint::from_schedule(&problem, &schedule).unwrap();
        let controls = start.physical_controls(&problem).unwrap();
        assert_eq!(controls.tunnel_opening, opening);
    }
}
