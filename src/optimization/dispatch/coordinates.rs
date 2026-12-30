//! Project physical trajectories to solver coordinates and decode solver iterates.

use crate::numerics::accuracy::PHYSICAL;
use crate::numerics::time_grid::map_rows;
use crate::optimization::start::{DiscreteControls, StartingPoint};
use crate::{
    Error, PreparedProblem, Schedule, deadline::Deadline, hydraulics::HydraulicTrajectory,
    schedule::trajectory::evaluate,
};
use oximo::expr::VarId;

pub(crate) struct DispatchVariables {
    pub storage: Vec<Vec<VarId>>,
    pub flow: Vec<Vec<VarId>>,
    pub tunnel_flow: Vec<Vec<VarId>>,
    pub river_withdrawal: Vec<Vec<VarId>>,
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
    pub head: Vec<Vec<f64>>,
    pub reserve_capacity: Option<crate::ReserveCapacity>,
}
impl DispatchInitial {
    pub(crate) fn new(
        p: &crate::PreparedProblem<'_>,
        start: &StartingPoint,
    ) -> Result<Self, Error> {
        let controls = start.physical_controls(p)?;
        let projected = start.on_time(&p.mesh.grid, &p.time)?;
        Ok(Self {
            controls,
            storage: projected.storage,
            flow: projected.flow,
            tunnel_flow: projected.tunnel_flow,
            river_withdrawal: projected.river_withdrawal,
            head: projected.head,
            reserve_capacity: projected.reserve_capacity,
        })
    }

    /// Routing columns of the starting flows, m³/s.
    pub(crate) fn columns(&self, p: &crate::PreparedProblem<'_>) -> Vec<f64> {
        let discharges = &p.routing.discharges;
        (p.routing).with_transfers(discharges.values(
            &self.flow,
            &self.tunnel_flow,
            &self.river_withdrawal,
        ))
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
        // A river that starts at a junction has no variables.
        for ((ids, row), &scale) in self
            .river_withdrawal
            .iter()
            .zip(&schedule.river_withdrawal)
            .zip(&self.river_flow_scale)
        {
            set(ids, row, 0., scale);
        }
        for (ids, row) in self
            .junction_head
            .iter()
            .zip(&schedule.head[problem.data.topology.nodes.junctions()])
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
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        let controls = self.physical_controls(problem, controls, x, deadline)?;
        problem.reconstruct_before(&controls, deadline)
    }

    fn physical_controls(
        &self,
        problem: &PreparedProblem<'_>,
        controls: &DiscreteControls,
        x: &[f64],
        deadline: Deadline,
    ) -> Result<crate::Controls, Error> {
        deadline.check()?;
        let case = problem.case();
        let layout = &problem.layout;
        // A control can always be chosen within its limits. What the solver may
        // still exceed is a limit on what follows from the controls.
        let unit_flow: Vec<Vec<f64>> = self
            .flow
            .iter()
            .enumerate()
            .map(|(g, row)| {
                row.iter()
                    .enumerate()
                    .map(|(t, i)| {
                        if controls.unit_on[g][layout.unit_flow(g).interval[t]] {
                            let limits = problem.data.operating.units[g]
                                [layout.unit_flow(g).interval[t]]
                                .flow;
                            (self.unit_flow_scale[g] * x[i.index()]).clamp(limits.min, limits.max)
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
        let rivers = case.system.rivers.len();
        let mut river_withdrawal = vec![vec![0.; case.intervals()]; rivers];
        for (river, ids) in self.river_withdrawal.iter().enumerate() {
            let Some(mesh) = layout.withdrawal(river) else {
                continue;
            };
            for (j, cells) in mesh.cells.iter().enumerate() {
                let q = ids[cells.start];
                let greatest = problem.data.operating.greatest_withdrawal(river, j);
                river_withdrawal[river][j] =
                    (self.river_flow_scale[river] * x[q.index()]).clamp(0., greatest);
            }
        }
        let junction_head: Vec<Vec<f64>> = self
            .junction_head
            .iter()
            .map(|row| row.iter().map(|i| x[i.index()]).collect())
            .collect();
        let nodes = problem.data.topology.nodes;
        let head_guess = if nodes.junctions().is_empty() {
            None
        } else {
            let mut head = vec![vec![0.; problem.mesh.dt.len()]; nodes.len()];
            for (n, row) in nodes.junctions().zip(&junction_head) {
                head[n] = layout.node(n).project_rates(row, &problem.mesh)?;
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
            unit_flow: map_rows(&unit_flow, |g, row| layout.unit_flow(g).mean_row(row, 0.))?,
            river_withdrawal,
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
        let physical_controls = self.physical_controls(problem, controls, x, deadline)?;
        // The hydraulic reconstruction needs controls, not the optimizer's
        // storage/flow trajectory. Materialize the latter only when the
        // reconstruction fails, as a point from which restoration may resume.
        match problem.reconstruct_before(&physical_controls, deadline) {
            Ok(physical) => return Ok(physical),
            Err(error) if error.failed_replay() || matches!(error, Error::Input(_)) => {}
            Err(error) => return Err(error),
        }
        let values = |ids: &[VarId], base: f64, scale: f64| -> Vec<f64> {
            ids.iter().map(|i| base + scale * x[i.index()]).collect()
        };
        let storage = self.storage.iter().zip(&problem.case().system.reservoirs);
        let flows = |rows: &[Vec<VarId>], scale: &[f64]| -> Vec<Vec<f64>> {
            let rows = rows.iter().zip(scale);
            rows.map(|(ids, &scale)| values(ids, 0., scale)).collect()
        };
        let states = HydraulicTrajectory {
            storage: storage
                .map(|(ids, r)| values(ids, r.storage.min, r.storage.max - r.storage.min))
                .collect(),
            junction_head: (self.junction_head.iter())
                .map(|ids| values(ids, 0., 1.))
                .collect(),
            columns: problem.routing.discharges.values(
                &flows(&self.flow, &self.unit_flow_scale),
                &flows(&self.tunnel_flow, &self.tunnel_flow_scale),
                &flows(&self.river_withdrawal, &self.river_flow_scale),
            ),
            iterations: 0,
        };
        let tolerance = tolerance.max(PHYSICAL);
        let mut schedule = evaluate(problem, &physical_controls, states, tolerance)?;
        // The controls do not reproduce this trajectory, whatever its errors.
        schedule.validation.feasible = false;
        Ok(schedule)
    }
}
