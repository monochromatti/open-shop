//! Hydraulic reconstruction, electrical production, value and operating residuals.

use super::validation::validate;
use crate::numerics::accuracy::PHYSICAL;
use crate::{
    Controls, Error, ObjectiveComponents, PreparedProblem, Schedule, ScheduleCase,
    deadline::Deadline,
    economics::gate_adjustment_cost,
    hydraulics::hydraulic_heads,
    numerics::time_grid::{TimeDiscretization, map_rows},
    operation::limit_equations::LimitValues,
};

/// Original-window quantities used by operating equations. Nonlinear physical
/// laws are evaluated on hydraulic cells, before these averages are taken.
pub(super) struct OperatingValues {
    pub(super) storage: Vec<Vec<f64>>,
    pub(super) unit_flow: Vec<Vec<f64>>,
    pub(super) unit_power: Vec<Vec<f64>>,
    pub(super) river_release: Vec<Vec<f64>>,
    pub(super) head: Vec<Vec<f64>>,
    pub(super) controls: crate::Controls,
}
impl OperatingValues {
    fn new<'a>(s: &'a Schedule) -> Result<Self, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let means = |rows: &[Vec<f64>],
                     grid: &dyn Fn(usize) -> &'a [f64]|
         -> Result<Vec<Vec<f64>>, Error> {
            rows.iter()
                .enumerate()
                .map(|(i, row)| {
                    TimeDiscretization::new(&s.operating_grid, grid(i))?.mean_row(row, 0.)
                })
                .collect()
        };
        Ok(Self {
            storage: map_rows(&s.storage, |r, row| {
                TimeDiscretization::new(&s.operating_grid, s.time.node(r))?
                    .states(std::slice::from_ref(row))
                    .map(|mut rows| rows.remove(0))
            })?,
            unit_flow: means(&s.unit_flow, &|g| s.time.unit_flow(g))?,
            unit_power: means(&s.unit_power, &|g| s.time.unit_power(g))?,
            river_release: means(&s.river_release, &|e| s.time.river_arrival(e))?,
            head: means(&s.head, &|n| s.time.node(n))?,
            controls: s.controls()?,
        })
    }
}

/// Machine quantities on intersections of the pressure cells at a plant.
/// Adjustable discharges are held; fixed-speed discharge follows pressure.
struct MachineTrajectories {
    head: Vec<Vec<f64>>,
    power: Vec<Vec<f64>>,
    plant_flow: Vec<Vec<f64>>,
    plant_power: Vec<Vec<f64>>,
}
impl MachineTrajectories {
    fn new(
        case: &ScheduleCase,
        topology: &crate::model::Topology,
        layout: &crate::model::time_layout::HydraulicLayout,
        head: &[Vec<f64>],
        discharge: &[Vec<f64>],
    ) -> Self {
        let s = &case.system;
        let mut values = Self {
            head: vec![vec![]; s.units.len()],
            power: vec![vec![]; s.units.len()],
            plant_flow: vec![vec![]; s.plants.len()],
            plant_power: vec![vec![]; s.plants.len()],
        };
        for (p, members) in topology.plant_units.iter().enumerate() {
            let mesh = layout.plant(p);
            let (source, target) = topology.unit_nodes[members[0]];
            let mut q = vec![0.; members.len()];
            for &time in &mesh.grid[..mesh.dt.len()] {
                for (i, &g) in members.iter().enumerate() {
                    q[i] = discharge[g][layout.unit_flow(g).cell_at(time)];
                }
                let total: f64 = q.iter().sum();
                let receiving = head[target][layout.node(target).cell_at(time)];
                let upstream = head[source][layout.node(source).cell_at(time)];
                let downstream = topology.outlet_level(p, total, receiving);
                let mut plant_power = 0.;
                for (i, &g) in members.iter().enumerate() {
                    let u = &s.units[g];
                    let h = (upstream - downstream - u.loss_factor * q[i].powi(2))
                        * u.mode.power_sign();
                    let power = u.trial_power(q[i], h);
                    values.head[g].push(h);
                    values.power[g].push(power);
                    plant_power += power;
                }
                values.plant_flow[p].push(total);
                values.plant_power[p].push(plant_power);
            }
        }
        values
    }
}

pub(crate) fn evaluate(
    problem: &crate::PreparedProblem<'_>,
    mut schedule: Schedule,
    junction_head: Vec<Vec<f64>>,
    reserve_capacity: Option<&crate::ReserveCapacity>,
    tolerance: f64,
) -> Result<Schedule, crate::Error> {
    schedule.time_error = None;
    let (case, topology, routing, operating) = (
        problem.case(),
        &problem.data.topology,
        &problem.routing,
        &problem.data.operating,
    );
    let columns = routing.physical_columns(&schedule);
    schedule.river_release = routing
        .releases
        .iter()
        .enumerate()
        .map(|(e, series)| {
            problem
                .layout
                .river_arrival(e)
                .grid
                .windows(2)
                .map(|w| series.integral(w[0], w[1]).value(&columns) / (w[1] - w[0]))
                .collect()
        })
        .collect();
    schedule.river_arrival_volume = routing
        .arrivals
        .iter()
        .enumerate()
        .map(|(e, row)| {
            row.iter()
                .enumerate()
                .map(|(t, rate)| {
                    3600. * problem.layout.river_arrival(e).dt[t] * rate.value(&columns)
                })
                .collect()
        })
        .collect();
    schedule.river_storage = routing
        .inventory
        .iter()
        .map(|row| row.iter().map(|v| v.value(&columns)).collect())
        .collect();
    schedule.head = hydraulic_heads(
        case,
        operating,
        routing,
        &problem.layout,
        &schedule.storage,
        &columns,
        junction_head,
    );
    let machines = MachineTrajectories::new(
        case,
        topology,
        &problem.layout,
        &schedule.head,
        &schedule.unit_flow,
    );
    schedule.unit_head = machines.head;
    schedule.unit_power = machines.power;
    schedule.plant_flow = machines.plant_flow;
    schedule.plant_power = machines.plant_power;
    let reserves = problem
        .data
        .reserves
        .assess(problem, &schedule, reserve_capacity)?;
    let reserve_error = reserves.violation;
    schedule.reserves = reserves.schedule;
    let values = OperatingValues::new(&schedule)?;
    let (outcomes, excess) = problem.limits.assess(
        case,
        &LimitValues {
            columns: &columns,
            power: &values.unit_power,
            storage: &values.storage,
            commitment: &values.controls.commitment,
        },
        &topology.plant_units,
    );
    schedule.limits = outcomes;
    let objective = objective_components(
        case,
        &schedule,
        &values,
        operating,
        topology,
        &problem.data.terminal,
        limit_cost(&schedule.limits),
    );
    schedule.gate_adjustment_cost = objective.gate_adjustment_cost;
    schedule.objective = objective.total();
    schedule.terminal_income = objective.terminal_income;
    schedule.validation = validate(problem, &schedule, &values, tolerance);
    schedule.validation.operating_limits = schedule
        .validation
        .operating_limits
        .max(excess)
        .max(reserve_error);
    schedule.validation.feasible &= excess.max(reserve_error) <= tolerance;
    Ok(schedule)
}

impl PreparedProblem<'_> {
    /// Recompute revenue, costs and inventory value from the supplied
    /// schedule's arrays and this case's coefficients. Reported objective and
    /// cost fields are ignored. Use reconstruction and replay to check physics.
    pub fn objective_components(&self, schedule: &Schedule) -> Result<ObjectiveComponents, Error> {
        let case = self.case();
        let system = &case.system;
        if schedule.operating_grid != case.grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        schedule.time.validate_schedule(schedule)?;
        if schedule.storage.len() != system.reservoirs.len()
            || schedule.unit_flow.len() != system.units.len()
            || schedule.plant_power.len() != system.plants.len()
            || schedule.tunnel_flow.len() != system.tunnels.len()
            || schedule.river_release.len() != system.rivers.len()
            || schedule
                .storage
                .iter()
                .chain(&schedule.unit_power)
                .chain(&schedule.unit_flow)
                .chain(&schedule.river_release)
                .chain(&schedule.river_storage)
                .chain(&schedule.tunnel_opening)
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(Error::Input(
                "schedule objects do not match the case".into(),
            ));
        }
        let values = OperatingValues::new(schedule)?;
        // Recompute the limits from the physical arrays on this problem's grid.
        // A schedule on another grid, for example a finer replay, supplies the
        // values that it reports.
        let mut columns = self.routing.primary_column_values(
            &schedule.unit_flow,
            &schedule.tunnel_flow,
            &schedule.river_withdrawal,
        );
        let plant_units = &self.data.topology.plant_units;
        let commitment = &values.controls.commitment;
        let cost = if columns.len() == self.routing.primary_columns {
            self.routing.complete_columns(&mut columns);
            let values = LimitValues {
                columns: &columns,
                power: &values.unit_power,
                storage: &values.storage,
                commitment,
            };
            limit_cost(&self.limits.assess(case, &values, plant_units).0)
        } else {
            self.limits
                .reported_cost(&schedule.limits, commitment, plant_units)?
        };
        let mut result = objective_components(
            case,
            schedule,
            &values,
            &self.data.operating,
            &self.data.topology,
            &self.data.terminal,
            cost,
        );
        (result.reserve_revenue, result.reserve_shortfall_cost) = self
            .data
            .reserves
            .objective_values(case, values.controls.reserve_capacity.as_ref())?;
        Ok(result)
    }
}

/// Whether any member of a group runs, in each interval.
pub(super) fn any_running(on: &[Vec<bool>], members: &[usize]) -> Vec<bool> {
    let intervals = 0..on.first().map_or(0, Vec::len);
    intervals
        .map(|t| members.iter().any(|&g| on[g][t]))
        .collect()
}

fn limit_cost(outcomes: &[crate::LimitOutcome]) -> f64 {
    outcomes.iter().map(|o| o.cost).sum()
}

fn objective_components(
    case: &ScheduleCase,
    schedule: &Schedule,
    values: &OperatingValues,
    operating: &crate::operation::data::OperatingData,
    topology: &crate::model::Topology,
    terminal: &crate::terminal::TerminalValues,
    limit_cost: f64,
) -> ObjectiveComponents {
    let mut result = ObjectiveComponents {
        limit_cost,
        reserve_revenue: schedule.reserves.as_ref().map_or(0., |r| r.revenue),
        reserve_shortfall_cost: schedule.reserves.as_ref().map_or(0., |r| r.shortfall_cost),
        gate_adjustment_cost: gate_adjustment_cost(&case.system.tunnels, &schedule.tunnel_opening),
        ..Default::default()
    };
    for (g, unit) in case.system.units.iter().enumerate() {
        for (t, &price) in operating.prices.iter().enumerate() {
            result.energy_revenue += price
                * unit.mode.power_sign()
                * values.unit_power[g][t]
                * (case.grid[t + 1] - case.grid[t]);
        }
    }
    let on = &values.controls.commitment;
    let mut change = |states: &crate::operation::States, on: &[bool]| {
        let [startup, shutdown] = states.costs(on);
        result.startup_cost += startup;
        result.shutdown_cost += shutdown;
    };
    for output in operating.outputs(topology) {
        change(output.states, &any_running(on, &output.members));
    }
    for (states, release) in operating.river_states.iter().zip(&values.river_release) {
        if let Some(river) = states {
            change(&river.states, &river.on(release));
        }
    }
    for r in 0..case.system.rivers.len() {
        result.transit_value += terminal.transit[r]
            * (*schedule.river_storage[r].last().unwrap() - schedule.river_storage[r][0]);
    }
    for (r, reservoir) in case.system.reservoirs.iter().enumerate() {
        if terminal.grouped[r] {
            continue;
        }
        result.reservoir_value += reservoir.water_value
            * (values.storage[r][case.intervals()] - reservoir.initial_storage);
    }
    result.terminal_income = terminal.evaluate(|r| {
        values.storage[r][case.intervals()] - case.system.reservoirs[r].initial_storage
    });
    for group in &result.terminal_income {
        result.reservoir_value += group.change;
    }
    result
}

impl PreparedProblem<'_> {
    #[cfg(test)]
    pub(crate) fn reconstruct_on_mesh(
        &self,
        controls: &Controls,
        grid: &[f64],
        transport_substeps: usize,
    ) -> Result<Schedule, Error> {
        if self.mesh.grid == grid && self.routing.transport_substeps == transport_substeps {
            self.reconstruct(controls)
        } else {
            self.on_mesh(grid, transport_substeps)?
                .reconstruct(controls)
        }
    }

    /// Recover controls from a trajectory on this problem's mesh. Adjustable
    /// discharge is held, while fixed-speed pump discharge is a state.
    pub(crate) fn held_controls(
        &self,
        schedule: &Schedule,
        mesh: &crate::numerics::time_grid::TimeDiscretization,
    ) -> Result<Controls, Error> {
        let controls = schedule.controls()?;
        if schedule.grid != mesh.grid
            || schedule.operating_grid != self.case().grid
            || schedule.unit_flow.len() != self.case().system.units.len()
        {
            return Err(Error::Input(
                "schedule and model time or unit axes differ".into(),
            ));
        }
        for (g, (unit, row)) in self
            .case()
            .system
            .units
            .iter()
            .zip(&schedule.unit_flow)
            .enumerate()
        {
            let mesh =
                TimeDiscretization::new(&schedule.operating_grid, schedule.time.unit_flow(g))?;
            if unit.pump_characteristic.is_none()
                && mesh.cells.iter().any(|cells| {
                    let q = row[cells.start];
                    row[cells.clone()].iter().any(|v| *v != q)
                })
            {
                return Err(Error::Input(format!(
                    "{}: adjustable discharge must be held on each operating interval",
                    unit.name
                )));
            }
        }
        Ok(controls)
    }

    /// Reconstruct physical states from controls without an optimization solver.
    /// The returned validation reports operating violations; reconstruction does
    /// not clip storage, heads, capacities or controls to make a schedule feasible.
    pub fn reconstruct(&self, controls: &Controls) -> Result<Schedule, Error> {
        self.reconstruct_before(controls, Deadline::default())
    }

    pub(crate) fn reconstruct_before(
        &self,
        controls: &Controls,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        deadline.check()?;
        controls.validate(self)?;
        let s = &self.case().system;
        let layout = &self.layout;
        let river_mesh = |e| layout.outlet(e).unwrap_or_else(|| layout.river_base());
        let trajectory =
            self.reconstruct_layout(controls, &self.layout, &self.routing, deadline)?;
        let mut columns = trajectory.columns;
        let mut schedule = Schedule {
            grid: self.mesh.grid.clone(),
            time: self.layout.schedule_time(&self.data.topology),
            transport_substeps: self.routing.transport_substeps,
            operating_grid: self.case().grid.clone(),
            storage: trajectory.storage,
            unit_flow: self
                .routing
                .columns
                .units
                .iter()
                .map(|range| columns[range.clone()].to_vec())
                .collect(),
            tunnel_opening: map_rows(&controls.tunnel_opening, |e, row| {
                layout.tunnel(e).hold_row(row)
            })?,
            commitment: map_rows(&controls.commitment, |g, row| {
                layout.unit_flow(g).hold_row(row)
            })?,
            tunnel_flow: self
                .routing
                .columns
                .tunnels
                .iter()
                .map(|range| columns[range.clone()].to_vec())
                .collect(),
            river_withdrawal: (0..s.rivers.len())
                .map(|e| vec![0.; river_mesh(e).dt.len()])
                .collect(),
            gate_adjustment_cost: 0.,
            reserves: None,
            limits: vec![],
            river_release: vec![],
            river_arrival_volume: vec![],
            river_storage: vec![],
            unit_power: vec![],
            unit_head: vec![],
            plant_flow: vec![],
            plant_power: vec![],
            head: vec![],
            terminal_income: Vec::new(),
            objective: 0.,
            solver_status: None,
            iterations: trajectory.iterations,
            validation: Default::default(),
            time_error: None,
        };
        for (k, &e) in self.routing.outlets.iter().enumerate() {
            schedule.river_withdrawal[e]
                .copy_from_slice(&columns[self.routing.columns.outlets[k].clone()]);
        }
        let nr = s.reservoirs.len();
        let junctions = trajectory.head[nr..nr + self.data.topology.junctions.len()].to_vec();
        deadline.check()?;
        let mut physical = evaluate(
            self,
            schedule,
            junctions,
            controls.reserve_capacity.as_ref(),
            PHYSICAL,
        )?;
        deadline.check()?;
        self.routing.complete_columns(&mut columns);
        let paths = if self.routing.has_dispersion {
            self.routing
                .storage_paths(&self.layout, &physical, deadline)?
        } else {
            vec![]
        };
        let path_excess = if paths.is_empty() {
            0.
        } else {
            self.storage_path_residual(&paths, &mut Vec::new())
        };
        let points = self
            .operating_points
            .with_trajectory(self, &physical, &columns, &paths);
        let excess = points
            .as_ref()
            .unwrap_or(&self.operating_points)
            .residual(self, &physical)?
            .max(path_excess);
        physical.validation.operating_limits = physical.validation.operating_limits.max(excess);
        physical.validation.feasible &= excess <= PHYSICAL;
        deadline.check()?;
        Ok(physical)
    }
}

#[cfg(test)]
mod tests {
    use crate::*;

    #[test]
    fn adjustable_generation_integrates_head_on_both_pressure_partitions() {
        let reservoir = |name: &str, elevation| Reservoir {
            inflow: Default::default(),
            name: name.into(),
            storage: Bounds::new(0., 1e6),
            initial_storage: 5e5,
            history: Default::default(),
            water_value: 0.,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation,
                slope: 1e-5,
                curvature: 1e-12,
            },
        };
        let case = ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![reservoir("Upper", 100.), reservoir("Lower", 20.)],
                plants: vec![Plant::new("Station", "Upper", "Lower")],
                units: vec![Unit::new(
                    "Unit",
                    "Station",
                    Bounds::new(0., 30.),
                    Bounds::new(0., 100.),
                    Bounds::new(0., 200.),
                    Efficiency::constant(0.9),
                )],
                ..Default::default()
            },
            vec![0., 1., 2.],
            vec![20., 100.],
        );
        let problem = PreparedProblem::new(&case).unwrap();
        let controls = Controls {
            commitment: vec![vec![true; 2]],
            unit_flow: vec![vec![10., 18.]],
            ..Default::default()
        };
        let grids = vec![vec![0., 0.25, 1., 1.75, 2.], vec![0., 0.5, 1., 1.25, 2.]];
        let layout = crate::model::time_layout::HydraulicLayout::local(
            &case,
            &problem.data.topology,
            &grids,
        )
        .unwrap();
        let routing = crate::river::Routing::on_layout(
            &case,
            &problem.data.topology,
            &problem.data.operating,
            &layout,
            1,
            crate::deadline::Deadline::default(),
        )
        .unwrap();
        let state = problem
            .reconstruct_layout(
                &controls,
                &layout,
                &routing,
                crate::deadline::Deadline::default(),
            )
            .unwrap();
        let flow = vec![state.columns[routing.columns.units[0].clone()].to_vec()];
        let machine = super::MachineTrajectories::new(
            &case,
            &problem.data.topology,
            &layout,
            &state.head,
            &flow,
        );
        let local = layout.plant(0).means(&machine.power, 0.).unwrap();
        let comparison = problem
            .reconstruct_on_mesh(&controls, &layout.plant(0).grid, 1)
            .unwrap();
        assert!(comparison.validation.feasible);
        let common =
            crate::numerics::time_grid::TimeDiscretization::new(&case.grid, &comparison.grid)
                .unwrap()
                .means(&comparison.unit_power, 0.)
                .unwrap();
        for (a, b) in local[0].iter().zip(&common[0]) {
            assert!((a - b).abs() < 1e-9);
        }
        for (r, row) in state.storage.iter().enumerate() {
            let last = if r == 0 {
                5e5 - 28. * 3600.
            } else {
                5e5 + 28. * 3600.
            };
            assert!((row.last().unwrap() - last).abs() < 1e-7);
        }
    }

    #[test]
    fn conserved_flux_value_matches_terminal_storage_and_historical_river_inventory() {
        let case = ScheduleCase {
            ..ScheduleCase::new(
                HydroSystem {
                    reservoirs: vec![Reservoir {
                        inflow: 3.0.into(),
                        name: "Lake".into(),
                        storage: Bounds::new(0., 1e6),
                        initial_storage: 5e5,
                        level: StorageCurve::Polynomial {
                            reference_volume: 0.,
                            elevation: 100.,
                            slope: 0.,
                            curvature: 0.,
                        },
                        water_value: 0.002,
                        history: Default::default(),
                    }],
                    boundaries: vec![Boundary {
                        name: "Sea".into(),
                        head: 20.0.into(),
                    }],
                    plants: vec![Plant::new("Station", "Lake", "Sea")],
                    units: vec![Unit::new(
                        "Unit",
                        "Station",
                        Bounds::new(0., 30.),
                        Bounds::new(0., 100.),
                        Bounds::new(0., 200.),
                        Efficiency::constant(0.9),
                    )],
                    rivers: vec![River {
                        minimum_flow: 0.,
                        switching: Default::default(),
                        name: "Reach".into(),
                        source: "Lake".into(),
                        target: "Sea".into(),
                        capacity: 20.,
                        transport: RiverTransport::Fixed { delay: 0.5 },
                        allocation: 1.,
                        inflow: 2.0.into(),
                        water_value: 0.003,
                        history: crate::History::steps(vec![-1., 0.], vec![6.]),
                    }],
                    ..Default::default()
                },
                vec![0., 1., 1.5],
                vec![100.; 2],
            )
        };
        let problem = PreparedProblem::new(&case).unwrap();
        let physical = problem
            .reconstruct(&Controls {
                commitment: vec![vec![true; 2]],
                unit_flow: vec![vec![10.; 2]],
                river_withdrawal: vec![vec![4.5, 13.5]],
                ..Default::default()
            })
            .unwrap();
        assert!(physical.validation.feasible, "{:?}", physical.validation);
        let mut columns: Vec<_> = physical
            .unit_flow
            .iter()
            .flatten()
            .copied()
            .chain(physical.river_withdrawal.iter().flatten().copied())
            .collect();
        problem.routing.complete_columns(&mut columns);
        let terminal = 0.002 * (physical.storage[0][2] - physical.storage[0][0])
            + 0.003 * (physical.river_storage[0][2] - physical.river_storage[0][0]);
        assert!((terminal + 105.3).abs() < 1e-8);
        assert!((problem.water_value.value(&columns) - terminal).abs() < 1e-8);
    }
}
