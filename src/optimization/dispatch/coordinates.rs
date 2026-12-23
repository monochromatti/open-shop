//! Project physical trajectories to solver coordinates and decode solver iterates.

use crate::numerics::accuracy::PHYSICAL;
use crate::optimization::start::{DiscreteControls, StartingPoint};
use crate::{Error, PreparedProblem, Schedule, Validation, deadline::Deadline};
use oximo::expr::VarId;

pub(crate) struct DispatchVariables {
    pub storage: Vec<Vec<VarId>>,
    pub flow: Vec<Vec<VarId>>,
    pub tunnel_flow: Vec<Vec<VarId>>,
    pub river_withdrawal: Vec<Vec<VarId>>,
    pub river_opening: Vec<Vec<VarId>>,
    /// Continuous tunnel gate positions by control interval.
    pub tunnel_opening: Vec<Vec<Option<VarId>>>,
    pub junction_head: Vec<Vec<VarId>>,
    pub unit_flow_scale: Vec<f64>,
    pub tunnel_flow_scale: Vec<f64>,
    pub river_flow_scale: Vec<f64>,
    pub reserve_capacity: Option<crate::reserves::CapacityIds>,
}

/// A starting trajectory expressed on the numerical partitions of this NLP.
/// Rate projection preserves water volume, including for nonnested grids.
pub(crate) struct DispatchInitial {
    pub controls: crate::Controls,
    pub storage: Vec<Vec<f64>>,
    pub flow: Vec<Vec<f64>>,
    pub tunnel_flow: Vec<Vec<f64>>,
    pub river_withdrawal: Vec<Vec<f64>>,
    pub river_opening: Vec<Vec<f64>>,
    pub head: Vec<Vec<f64>>,
    pub reserve_capacity: Option<crate::ReserveCapacity>,
}
impl DispatchInitial {
    pub(crate) fn new(
        p: &crate::PreparedProblem<'_>,
        start: &StartingPoint,
    ) -> Result<Self, Error> {
        let controls = start.physical_controls(p)?;
        let projected = start.on_time(&p.mesh.grid, &p.layout.schedule_time(&p.data.topology))?;
        Ok(Self {
            controls,
            storage: projected.storage,
            flow: projected.flow,
            tunnel_flow: projected.tunnel_flow,
            river_withdrawal: projected.river_withdrawal,
            river_opening: projected.river_opening,
            head: projected.head,
            reserve_capacity: projected.reserve_capacity,
        })
    }
}

impl DispatchVariables {
    /// Values of the variables that `schedule`, on the partitions of this
    /// program, determines directly.
    pub(crate) fn states(
        &self,
        problem: &PreparedProblem<'_>,
        schedule: &Schedule,
    ) -> Vec<(usize, f64)> {
        let case = problem.case();
        let mut states = Vec::new();
        let mut set = |ids: &[VarId], values: &[f64], base: f64, scale: f64| {
            let values = values.iter().map(|v| (v - base) / scale);
            states.extend(ids.iter().map(|id| id.index()).zip(values));
        };
        for ((ids, row), r) in self
            .storage
            .iter()
            .zip(&schedule.storage)
            .zip(&case.system.reservoirs)
        {
            set(ids, row, r.storage.min, r.storage.max - r.storage.min);
        }
        for ((ids, row), &scale) in self
            .flow
            .iter()
            .zip(&schedule.unit_flow)
            .zip(&self.unit_flow_scale)
        {
            set(ids, row, 0., scale);
        }
        for ((ids, row), &scale) in self
            .tunnel_flow
            .iter()
            .zip(&schedule.tunnel_flow)
            .zip(&self.tunnel_flow_scale)
        {
            set(ids, row, 0., scale);
        }
        for (k, &e) in problem.routing.outlets.iter().enumerate() {
            let scale = self.river_flow_scale[e];
            set(
                &self.river_withdrawal[k],
                &schedule.river_withdrawal[e],
                0.,
                scale,
            );
            set(&self.river_opening[k], &schedule.river_opening[e], 0., 1.);
        }
        for (ids, row) in self
            .junction_head
            .iter()
            .zip(&schedule.head[case.system.reservoirs.len()..])
        {
            set(ids, row, 0., 1.);
        }
        for (e, row) in self.tunnel_opening.iter().enumerate() {
            let mesh = problem.layout.tunnel(e);
            for (id, cells) in row.iter().zip(&mesh.cells) {
                if let Some(id) = id {
                    states.push((id.index(), schedule.tunnel_opening[e][cells.start]));
                }
            }
        }
        states
    }

    /// The schedule that physically follows from the controls of `x`.
    pub(crate) fn replay(
        &self,
        problem: &PreparedProblem<'_>,
        controls: &DiscreteControls,
        x: &[f64],
        tolerance: f64,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let controls = self.physical_controls(problem, controls, x, tolerance, deadline)?;
        problem.reconstruct_before(&controls, deadline)
    }

    fn physical_controls(
        &self,
        problem: &PreparedProblem<'_>,
        controls: &DiscreteControls,
        x: &[f64],
        tolerance: f64,
        deadline: Deadline,
    ) -> Result<crate::Controls, Error> {
        deadline.check()?;
        let (case, routing) = (problem.case(), &problem.routing);
        let layout = &problem.layout;
        let river_mesh = |r| layout.outlet(r).unwrap_or_else(|| layout.river_base());
        // Project only solver-sized bound roundoff in the physical controls.
        // Independent reconstruction then checks all equations and restrictions.
        let roundoff_to_bounds = |x: f64, bounds: crate::Bounds, scale: f64| {
            if x >= bounds.min - tolerance * scale && x <= bounds.max + tolerance * scale {
                x.clamp(bounds.min, bounds.max)
            } else {
                x
            }
        };
        let unit_flow: Vec<Vec<f64>> = self
            .flow
            .iter()
            .enumerate()
            .map(|(g, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, i)| {
                        if controls.unit_on[g][layout.unit_flow(g).interval[t]] {
                            roundoff_to_bounds(
                                self.unit_flow_scale[g] * x[i.index()],
                                problem.data.operating.units[g][layout.unit_flow(g).interval[t]]
                                    .flow,
                                self.unit_flow_scale[g],
                            )
                        } else {
                            0.
                        }
                    })
                    .collect()
            })
            .collect();
        let reserve_capacity = self
            .reserve_capacity
            .as_ref()
            .map(|ids| crate::reserves::read_capacity(ids, |id| x[id.index()]));
        let tunnel_opening: Vec<Vec<f64>> = problem
            .data
            .operating
            .tunnels
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, p)| {
                        let law = &p.positions[controls.gate_position[e][t]];
                        self.tunnel_opening[e][t].map_or(law.opening, |b| {
                            x[b.index()].clamp(law.range.min, law.range.max)
                        })
                    })
                    .collect()
            })
            .collect();
        let mut river_opening = vec![vec![0.; case.prices.len()]; case.system.rivers.len()];
        for (k, &river) in routing.outlets.iter().enumerate() {
            river_opening[river] = river_mesh(river)
                .cells
                .iter()
                .enumerate()
                .map(|(t, cells)| {
                    roundoff_to_bounds(
                        x[self.river_opening[k][cells.start].index()],
                        problem.data.operating.river_gate[river][t],
                        1.,
                    )
                })
                .collect();
        }
        let junction_head: Vec<Vec<f64>> = self
            .junction_head
            .iter()
            .map(|row| row.iter().map(|i| x[i.index()]).collect())
            .collect();
        let nr = case.system.reservoirs.len();
        let nj = case.system.junctions.len();
        let head_guess = if nj == 0 {
            None
        } else {
            let mut head =
                vec![vec![0.; problem.mesh.dt.len()]; nr + nj + case.system.boundaries.len()];
            for (j, row) in junction_head.iter().enumerate() {
                head[nr + j] = layout.node(nr + j).project_rates(row, &problem.mesh)?;
            }
            Some(crate::HeadGuess {
                grid: problem.mesh.grid.clone(),
                head,
            })
        };
        Ok(crate::Controls {
            head_guess,
            reserve_capacity,
            commitment: controls.unit_on.clone(),
            unit_flow: unit_flow
                .iter()
                .enumerate()
                .map(|(g, row)| layout.unit_flow(g).mean_row(row, 0.))
                .collect::<Result<Vec<_>, _>>()?,
            river_opening,
            tunnel_opening,
        })
    }

    pub(crate) fn reconstruct(
        &self,
        problem: &PreparedProblem<'_>,
        controls: &DiscreteControls,
        x: &[f64],
        tolerance: f64,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let (case, routing) = (problem.case(), &problem.routing);
        let layout = &problem.layout;
        let river_mesh = |r| layout.outlet(r).unwrap_or_else(|| layout.river_base());
        let physical_controls =
            self.physical_controls(problem, controls, x, tolerance, deadline)?;
        // The hydraulic reconstruction needs controls, not the optimizer's
        // storage/flow trajectory. Materialize the latter only when the
        // reconstruction fails, as a point from which restoration may resume.
        match problem.reconstruct_before(&physical_controls, deadline) {
            Ok(physical) => return Ok(physical),
            Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => {}
            Err(error) => return Err(error),
        }
        let junction_head = self
            .junction_head
            .iter()
            .map(|row| row.iter().map(|i| x[i.index()]).collect())
            .collect();
        let unit_flow = self
            .flow
            .iter()
            .zip(&self.unit_flow_scale)
            .map(|(row, scale)| row.iter().map(|i| scale * x[i.index()]).collect())
            .collect();
        let storage = self
            .storage
            .iter()
            .enumerate()
            .map(|(r, row)| {
                let bounds = case.system.reservoirs[r].storage;
                row.iter()
                    .map(|i| bounds.min + (bounds.max - bounds.min) * x[i.index()])
                    .collect()
            })
            .collect();
        let tunnel_flow = self
            .tunnel_flow
            .iter()
            .enumerate()
            .map(|(e, row)| {
                row.iter()
                    .map(|i| self.tunnel_flow_scale[e] * x[i.index()])
                    .collect()
            })
            .collect();
        let mut schedule = Schedule {
            grid: problem.mesh.grid.clone(),
            time: problem.layout.schedule_time(&problem.data.topology),
            transport_substeps: problem.routing.transport_substeps,
            operating_grid: case.grid.clone(),
            storage,
            unit_flow,
            tunnel_flow,
            tunnel_opening: physical_controls
                .tunnel_opening
                .iter()
                .enumerate()
                .map(|(e, row)| layout.tunnel(e).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            gate_adjustment_cost: 0.,
            reserves: None,
            river_withdrawal: (0..case.system.rivers.len())
                .map(|e| vec![0.; river_mesh(e).dt.len()])
                .collect(),
            river_opening: physical_controls
                .river_opening
                .iter()
                .enumerate()
                .map(|(e, row)| river_mesh(e).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            observed_flow: Vec::new(),
            observed_volume: Vec::new(),
            river_release: Vec::new(),
            river_arrival_volume: Vec::new(),
            river_storage: Vec::new(),
            unit_power: Vec::new(),
            unit_head: Vec::new(),
            plant_flow: Vec::new(),
            plant_power: Vec::new(),
            head: Vec::new(),
            commitment: controls
                .unit_on
                .iter()
                .enumerate()
                .map(|(g, row)| layout.unit_flow(g).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            soft_slacks: vec![],
            soft_penalty_cost: 0.,
            release_shortfall_volume: vec![],
            release_penalty_cost: 0.,
            terminal_income: Vec::new(),
            objective: 0.,
            solver_status: None,
            iterations: 0,
            validation: Validation::default(),
            time_error: None,
        };
        for (k, &river) in routing.outlets.iter().enumerate() {
            schedule.river_withdrawal[river] = self.river_withdrawal[k]
                .iter()
                .map(|i| self.river_flow_scale[river] * x[i.index()])
                .collect();
        }
        let mut schedule = crate::schedule::trajectory::evaluate(
            problem,
            schedule,
            junction_head,
            physical_controls.reserve_capacity.as_ref(),
            tolerance.max(PHYSICAL),
        )?;
        schedule.validation.feasible = false;
        Ok(schedule)
    }
}
