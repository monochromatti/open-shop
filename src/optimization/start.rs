//! Discrete decisions and the trajectory from which nonlinear dispatch starts.

use crate::numerics::time_grid::map_rows;
use crate::{Bounds, Error, Schedule};

/// Decisions dispatch holds fixed.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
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
        // Means over the control intervals, moved into their ranges.
        let means = |rows: &[Vec<f64>],
                     mesh: &dyn Fn(usize) -> Result<TimeDiscretization, Error>,
                     range: &dyn Fn(usize, usize) -> Bounds| {
            let row = |(i, row): (usize, &Vec<f64>)| {
                let means = mesh(i)?.mean_row(row, 0.)?;
                let within = |(t, v): (usize, &f64)| v.clamp(range(i, t).min, range(i, t).max);
                Ok(means.iter().enumerate().map(within).collect())
            };
            rows.iter()
                .enumerate()
                .map(row)
                .collect::<Result<_, Error>>()
        };
        let outlet = |e| mesh(self.time.river_withdrawal(e));
        let operating = &p.data.operating;
        Ok(crate::Controls {
            reserve_capacity: self.reserve_capacity.clone(),
            head_guess: Some(crate::HeadGuess {
                grid: self.grid.clone(),
                head: map_rows(&self.head, |n, row| {
                    mesh(self.time.node(n))?.project_rates(row, &target)
                })?,
            }),
            commitment: self.controls.unit_on.clone(),
            unit_flow: means(&self.flow, &|g| mesh(self.time.unit_flow(g)), &|g, t| {
                if self.controls.unit_on[g][t] {
                    operating.units[g][t].flow
                } else {
                    Bounds::new(0., 0.)
                }
            })?,
            river_withdrawal: means(&self.river_withdrawal, &outlet, &|e, t| {
                Bounds::new(0., operating.greatest_withdrawal(e, t))
            })?,
            river_opening: means(&self.river_opening, &outlet, &|e, t| {
                operating.river_opening[e][t]
            })?,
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
        let release = map_rows(&result.river_release, |e, row| {
            crate::numerics::time_grid::TimeDiscretization::new(
                &problem.case().grid,
                result.time.river_arrival(e),
            )?
            .mean_row(row, 0.)
        })?;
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
                    .limits
                    .rivers
                    .iter()
                    .map(|d| {
                        let states = problem.data.operating.river_states[d.river].as_ref();
                        states.unwrap().on(&release[d.river])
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
        let rates = |rows: &[Vec<f64>], part: fn(&crate::ScheduleTime, usize) -> &[f64]| {
            let rows = rows.iter().enumerate();
            rows.map(|(i, row)| project(row, part(&self.time, i), part(time, i)))
                .collect::<Result<Vec<_>, _>>()
        };
        Ok(Self {
            grid: grid.to_vec(),
            time: time.clone(),
            transport_substeps: self.transport_substeps,
            controls: self.controls.clone(),
            tunnel_opening: self.tunnel_opening.clone(),
            storage: map_rows(&self.storage, |r, row| {
                mesh(self.time.node(r))?.project_states(row, &mesh(time.node(r))?)
            })?,
            flow: rates(&self.flow, |time, g| time.unit_flow(g))?,
            tunnel_flow: rates(&self.tunnel_flow, |time, e| time.tunnel(e))?,
            river_withdrawal: rates(&self.river_withdrawal, |time, r| time.river_withdrawal(r))?,
            river_opening: rates(&self.river_opening, |time, r| time.river_withdrawal(r))?,
            head: rates(&self.head, |time, n| time.node(n))?,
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
            inflow: Default::default(),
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
            history: Default::default(),
        };
        let mut tunnel = crate::Tunnel::new("Link", "Upper", "Lower", 10., 5.);
        tunnel.gate = Some(crate::Gate::between(0.2, 1.));
        let case = ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![lake("Upper", 100.), lake("Lower", 20.)],
                tunnels: vec![tunnel],
                ..Default::default()
            },
            vec![0., 1., 2.],
            vec![0.; 2],
        );
        let problem = PreparedProblem::new(&case).unwrap();
        let opening = vec![vec![0.3, 0.75]];
        let controls = crate::Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![],
            unit_flow: vec![],
            river_withdrawal: vec![],
            river_opening: vec![],
            tunnel_opening: opening.clone(),
        };
        let schedule = problem.reconstruct(&controls).unwrap();
        let start = StartingPoint::from_schedule(&problem, &schedule).unwrap();
        let controls = start.physical_controls(&problem).unwrap();
        assert_eq!(controls.tunnel_opening, opening);
    }
}
