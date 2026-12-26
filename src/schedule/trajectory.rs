//! Hydraulic reconstruction, electrical production, value and operating residuals.

use crate::numerics::accuracy::{HEAD, PHYSICAL};
use crate::{
    Controls, Error, ObjectiveComponents, PreparedProblem, Schedule, ScheduleCase, Validation,
    deadline::Deadline,
    economics::gate_adjustment_cost,
    hydraulics::hydraulic_heads,
    numerics::time_grid::TimeDiscretization,
    operation::{
        limit_equations::LimitValues,
        limits::{Part, State},
    },
};

/// Original-window quantities used by operating equations. Nonlinear physical
/// laws are evaluated on hydraulic cells, before these averages are taken.
struct OperatingValues {
    storage: Vec<Vec<f64>>,
    unit_flow: Vec<Vec<f64>>,
    unit_power: Vec<Vec<f64>>,
    plant_flow: Vec<Vec<f64>>,
    plant_power: Vec<Vec<f64>>,
    river_release: Vec<Vec<f64>>,
    head: Vec<Vec<f64>>,
    controls: crate::Controls,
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
            storage: s
                .storage
                .iter()
                .enumerate()
                .map(|(r, row)| {
                    TimeDiscretization::new(&s.operating_grid, s.time.node(r))?
                        .states(std::slice::from_ref(row))
                        .map(|mut rows| rows.remove(0))
                })
                .collect::<Result<Vec<_>, _>>()?,
            unit_flow: means(&s.unit_flow, &|g| s.time.unit_flow(g))?,
            unit_power: means(&s.unit_power, &|g| s.time.unit_power(g))?,
            plant_flow: means(&s.plant_flow, &|p| s.time.plant(p))?,
            plant_power: means(&s.plant_power, &|p| s.time.plant(p))?,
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
        &topology.plant_units,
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
            &self.data.topology.plant_units,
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
fn any_running(on: &[Vec<bool>], members: &[usize]) -> Vec<bool> {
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
    plant_units: &[Vec<usize>],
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
    for (states, on) in operating.unit_states.iter().zip(on) {
        change(states, on);
    }
    for (states, members) in operating.plant_states.iter().zip(plant_units) {
        change(states, &any_running(on, members));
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

fn validate(
    problem: &crate::PreparedProblem<'_>,
    schedule: &Schedule,
    values: &OperatingValues,
    tolerance: f64,
) -> Validation {
    let (case, topology, routing, operating) = (
        problem.case(),
        &problem.data.topology,
        &problem.routing,
        &problem.data.operating,
    );
    let layout = &problem.layout;
    let mut result = Validation {
        feasible: true,
        ..Default::default()
    };
    let violation = |value: f64, lo: f64, hi: f64, scale: f64| {
        if value.is_finite() {
            (lo - value).max(value - hi).max(0.) / scale
        } else {
            f64::INFINITY
        }
    };
    let mut columns: Vec<_> = schedule
        .unit_flow
        .iter()
        .flatten()
        .copied()
        .chain(schedule.tunnel_flow.iter().flatten().copied())
        .chain(
            routing
                .outlets
                .iter()
                .flat_map(|&r| schedule.river_withdrawal[r].iter().copied()),
        )
        .collect();
    routing.complete_columns(&mut columns);
    result.operating_limits = result
        .operating_limits
        .max(problem.limits.residual_between(case, routing, &columns))
        .max(
            problem
                .data
                .interlocks
                .residual(&values.controls.commitment, &values.controls.tunnel_opening),
        )
        .max(
            problem
                .level_windows
                .residual(case, &schedule.storage, &columns),
        );
    for (r, series) in routing.releases.iter().enumerate() {
        let mesh = layout.river_arrival(r);
        for (k, rate) in series.rates.iter().enumerate() {
            let period = case
                .grid
                .partition_point(|time| *time <= series.grid[k])
                .saturating_sub(1)
                .min(case.intervals() - 1);
            result.operating_limits = result.operating_limits.max(violation(
                rate.value(&columns),
                0.,
                operating.river_capacity[r][period],
                case.system.rivers[r].capacity.max(1.),
            ));
        }
        for t in 0..mesh.dt.len() {
            let seconds = 3600. * mesh.dt[t];
            let balance = (schedule.river_storage[r][t + 1] - schedule.river_storage[r][t])
                / seconds
                - schedule.river_release[r][t]
                + schedule.river_arrival_volume[r][t] / seconds;
            result.water_balance = result.water_balance.max(if balance.is_finite() {
                balance.abs()
            } else {
                f64::INFINITY
            });
        }
    }
    result.operating_limits = result
        .operating_limits
        .max(routing.paths.operating_residual(case, operating, &columns));
    for &e in &routing.outlets {
        let mesh = layout.outlet(e).unwrap();
        let river = &case.system.rivers[e];
        let source = case
            .system
            .reservoirs
            .iter()
            .position(|r| r.name == river.source)
            .unwrap();
        for t in 0..mesh.dt.len() {
            let j = mesh.interval[t];
            let h = schedule.head[source][t];
            let gate = schedule.river_opening[e][t];
            let expected = match &topology.river_passages[e] {
                Some(passage) => passage.free_discharge(h, gate),
                // A command is held over its operating interval.
                None => schedule.river_withdrawal[e][mesh.cells[j].start].max(0.),
            };
            result.water_balance = result
                .water_balance
                .max((schedule.river_withdrawal[e][t] - expected).abs());
            let limits = operating.river_opening[e][j];
            result.operating_limits = result
                .operating_limits
                .max(violation(gate, limits.min, limits.max, 1.));
        }
    }
    for (r, reservoir) in case.system.reservoirs.iter().enumerate() {
        let mesh = layout.node(r);
        let scale = (reservoir.storage.max - reservoir.storage.min).max(1.);
        result.operating_limits = result
            .operating_limits
            .max((schedule.storage[r][0] - reservoir.initial_storage).abs() / scale);
        for (t, &volume) in schedule.storage[r].iter().enumerate() {
            let bounds = match mesh.vertices.binary_search(&t) {
                Ok(j) => operating.reservoirs[r].storage[j],
                Err(_) => operating.reservoirs[r].interval_storage[mesh.interval[t]],
            };
            result.operating_limits = result
                .operating_limits
                .max(violation(volume, bounds.min, bounds.max, scale));
        }
        for (t, vertices) in routing.storage_shape[r].iter().enumerate() {
            for (f, c) in vertices {
                let volume = (1. - f) * schedule.storage[r][t]
                    + f * schedule.storage[r][t + 1]
                    + c.value(&columns);
                result.operating_limits = result.operating_limits.max(violation(
                    volume,
                    operating.reservoirs[r].interval_storage[mesh.interval[t]].min,
                    operating.reservoirs[r].interval_storage[mesh.interval[t]].max,
                    scale,
                ));
            }
        }
        for t in 0..mesh.dt.len() {
            let j = mesh.interval[t];
            let net = operating.reservoirs[r].inflow[j]
                + routing.reservoir_net[r][t].value(&columns)
                + topology.incidence[r]
                    .iter()
                    .map(|&(u, sign)| {
                        sign * schedule.unit_flow[u][layout.unit_flow(u).cell_at(mesh.grid[t])]
                    })
                    .sum::<f64>()
                + topology.tunnel_incidence[r]
                    .iter()
                    .map(|&(e, sign)| sign * schedule.tunnel_flow[e][t])
                    .sum::<f64>();
            let rate = (schedule.storage[r][t + 1] - schedule.storage[r][t]) / (3600. * mesh.dt[t]);
            let error = (rate - net).abs();
            result.water_balance = result.water_balance.max(if error.is_finite() {
                error
            } else {
                f64::INFINITY
            });
        }
    }
    let nr = case.system.reservoirs.len();
    for (j, junction) in case.system.junctions.iter().enumerate() {
        let node = nr + j;
        let mesh = layout.node(node);
        for t in 0..mesh.dt.len() {
            let net = topology.incidence[node]
                .iter()
                .map(|&(u, sign)| {
                    sign * schedule.unit_flow[u][layout.unit_flow(u).cell_at(mesh.grid[t])]
                })
                .sum::<f64>()
                + topology.tunnel_incidence[node]
                    .iter()
                    .map(|&(e, sign)| sign * schedule.tunnel_flow[e][t])
                    .sum::<f64>();
            result.water_balance = result.water_balance.max(net.abs());
            result.operating_limits = result.operating_limits.max(violation(
                schedule.head[node][t],
                junction.head.min,
                junction.head.max,
                junction.head.max.abs().max(1.),
            ));
        }
    }
    for (e, tunnel) in case.system.tunnels.iter().enumerate() {
        let mesh = layout.tunnel(e);
        for t in 0..mesh.dt.len() {
            let j = mesh.interval[t];
            let interval = &operating.tunnels[e][j];
            let opening = schedule.tunnel_opening[e][t];
            let Some(law) = interval.position_of(opening).map(|i| interval.positions[i]) else {
                result.operating_limits = f64::INFINITY;
                continue;
            };
            let (a, b) = topology.tunnel_nodes[e];
            let q = schedule.tunnel_flow[e][t];
            let error = if law.opening == 0. {
                // Flow is checked by its zero-capacity bound below; closed gates
                // impose no pressure law.
                0.
            } else {
                let law = crate::hydraulics::passage::TunnelLaw::new(problem, e, opening);
                law.residual(
                    schedule.head[a][layout.node(a).cell_at(mesh.grid[t])],
                    schedule.head[b][layout.node(b).cell_at(mesh.grid[t])],
                    q,
                )
                .abs()
            };
            result.pressure_balance = result.pressure_balance.max(error);
            let capacity = if law.opening == 0. {
                0.
            } else {
                interval.capacity
            };
            result.operating_limits = result.operating_limits.max(violation(
                q,
                if topology.tunnel_outfalls[e].is_some() {
                    0.
                } else {
                    -capacity
                },
                capacity,
                tunnel.capacity.max(1.),
            ));
        }
    }
    for (i, u) in case.system.units.iter().enumerate() {
        let mesh = layout.plant(topology.unit_plants[i]);
        let residual = operating.unit_states[i].residual(&values.controls.commitment[i]);
        result.operating_limits = result.operating_limits.max(residual);
        for t in 0..case.intervals() {
            let limits = &operating.units[i][t];
            let previous_q = if t == 0 {
                operating.unit_previous[i].flow.map(|p| p.mean)
            } else {
                Some(values.unit_flow[i][t - 1])
            };
            if let Some(previous) = previous_q {
                result.operating_limits = result.operating_limits.max(violation(
                    values.unit_flow[i][t] - previous,
                    limits.flow_change.down.map_or(f64::NEG_INFINITY, |x| -x),
                    limits.flow_change.up.unwrap_or(f64::INFINITY),
                    u.flow.max.max(1.),
                ));
            }
            let previous_p = if t == 0 {
                operating.unit_previous[i].power.map(|p| p.mean)
            } else {
                Some(values.unit_power[i][t - 1])
            };
            if let Some(previous) = previous_p {
                let (start, stop) =
                    operating.unit_states[i].transitions(&values.controls.commitment[i], t);
                result.operating_limits = result.operating_limits.max(violation(
                    values.unit_power[i][t] - previous,
                    limits.power_change.down.map_or(f64::NEG_INFINITY, |x| {
                        -x - if stop { limits.stopping_power_min } else { 0. }
                    }),
                    limits.power_change.up.map_or(f64::INFINITY, |x| {
                        x + if start { limits.power.min } else { 0. }
                    }),
                    u.power.max.max(1.),
                ));
            }
            if limits
                .forced
                .is_some_and(|state| state != values.controls.commitment[i][t])
            {
                result.operating_limits = f64::INFINITY;
            }
            if let Some(p) = limits.fixed_power {
                result.operating_limits = result
                    .operating_limits
                    .max((values.unit_power[i][t] - p).abs() / u.power.max.max(1.));
            }
            if let Some(q) = limits.fixed_flow {
                result.operating_limits = result
                    .operating_limits
                    .max((values.unit_flow[i][t] - q).abs() / u.flow.max.max(1.));
            }
        }
        for t in 0..mesh.dt.len() {
            let j = mesh.interval[t];
            let limits = &operating.units[i][j];
            let on = values.controls.commitment[i][j];
            let q = schedule.unit_flow[i][layout.unit_flow(i).cell_at(mesh.grid[t])];
            let p = schedule.unit_power[i][t];
            let h = schedule.unit_head[i][t];
            result.operating_limits = result.operating_limits.max(violation(
                q,
                if on { limits.flow.min } else { 0. },
                if on { limits.flow.max } else { 0. },
                u.flow.max.max(1.),
            ));
            result.operating_limits = result.operating_limits.max(violation(
                p,
                if on { limits.power.min } else { 0. },
                if on { limits.power.max } else { 0. },
                u.power.max.max(1.),
            ));
            if on && let Some(characteristic) = &u.pump_characteristic {
                result.operating_limits = result
                    .operating_limits
                    .max((q - characteristic.trial_discharge(h)).abs() / u.flow.max.max(1.));
            }
            if on
                && u.pump_characteristic.is_none()
                && let crate::Efficiency::Table(table) = &u.efficiency
            {
                let minimum = table.envelope_data(h, false).value;
                let maximum = table.envelope_data(h, true).value;
                result.operating_limits =
                    result
                        .operating_limits
                        .max(violation(q, minimum, maximum, u.flow.max.max(1.)));
            }
            if on {
                result.operating_limits = result
                    .operating_limits
                    .max((-q * h).max(0.) / (u.flow.max.max(1.) * HEAD));
                let eta = crate::hydraulics::machine::hydraulic_efficiency(u, q, h);
                result.operating_limits =
                    result
                        .operating_limits
                        .max(violation(eta, u.minimum_efficiency, 1., 1.));
            }
            if on {
                result.operating_limits = result.operating_limits.max(violation(
                    h,
                    u.head.min,
                    u.head.max,
                    u.head.max.max(1.),
                ));
            }
        }
    }
    for limit in &operating.heads {
        let level = |node: usize, j: usize| {
            if node < case.system.reservoirs.len() {
                case.system.reservoirs[node]
                    .level
                    .trial_level(values.storage[node][j])
            } else {
                values.head[node][j]
            }
        };
        for (j, bounds) in limit.bounds.iter().enumerate() {
            let on = |g: usize| values.controls.commitment[g][j];
            let (applies, difference) = match limit.when {
                Some(State::Starting(g)) => (
                    operating.unit_states[g]
                        .transitions(&values.controls.commitment[g], j)
                        .0,
                    level(limit.from, j) - level(limit.to, j),
                ),
                when => (
                    match when {
                        Some(State::Running(Part::Unit(g))) => on(g),
                        Some(State::Running(Part::Plant(p))) => {
                            topology.plant_units[p].iter().any(|&g| on(g))
                        }
                        _ => true,
                    },
                    values.head[limit.from][j] - values.head[limit.to][j],
                ),
            };
            if applies {
                result.operating_limits = result
                    .operating_limits
                    .max(violation(difference, bounds.min, bounds.max, HEAD));
            }
        }
    }
    for (river, release) in operating.river_states.iter().zip(&values.river_release) {
        let Some(river) = river else { continue };
        let on = river.on(release);
        let kept = river.forced.iter().zip(&on);
        if kept
            .clone()
            .any(|(forced, on)| forced.is_some_and(|f| f != *on))
        {
            result.operating_limits = f64::INFINITY;
        }
        result.operating_limits = result.operating_limits.max(river.states.residual(&on));
    }
    for i in 0..case.system.plants.len() {
        let members = &topology.plant_units[i];
        let on = any_running(&values.controls.commitment, members);
        let residual = operating.plant_states[i].residual(&on);
        result.operating_limits = result.operating_limits.max(residual);
        let q_scale = members
            .iter()
            .map(|&g| case.system.units[g].flow.max)
            .sum::<f64>()
            .max(1.);
        let p_scale = members
            .iter()
            .map(|&g| case.system.units[g].power.max)
            .sum::<f64>()
            .max(1.);
        for (t, &running) in on.iter().enumerate() {
            let limits = &operating.plants[i][t];
            if limits.forced.is_some_and(|state| state != running) {
                result.operating_limits = f64::INFINITY;
            }
            if let Some(p) = limits.fixed_power {
                result.operating_limits = result
                    .operating_limits
                    .max((values.plant_power[i][t] - p).abs() / p_scale);
            }
            if let Some(q) = limits.fixed_flow {
                result.operating_limits = result
                    .operating_limits
                    .max((values.plant_flow[i][t] - q).abs() / q_scale);
            }
            result.operating_limits = result.operating_limits.max(violation(
                values.plant_flow[i][t],
                if running { limits.flow.min } else { 0. },
                limits.flow.max,
                q_scale,
            ));
            result.operating_limits = result.operating_limits.max(violation(
                values.plant_power[i][t],
                if running { limits.power.min } else { 0. },
                limits.power.max,
                p_scale,
            ));
            let prior_q = if t == 0 {
                operating.plant_previous[i].flow.map(|p| p.mean)
            } else {
                Some(values.plant_flow[i][t - 1])
            };
            if let Some(prior) = prior_q {
                let change = values.plant_flow[i][t] - prior;
                result.operating_limits = result.operating_limits.max(violation(
                    change,
                    limits.flow_change.down.map_or(f64::NEG_INFINITY, |x| -x),
                    limits.flow_change.up.unwrap_or(f64::INFINITY),
                    q_scale,
                ));
            }
            let prior_p = if t == 0 {
                operating.plant_previous[i].power.map(|p| p.mean)
            } else {
                Some(values.plant_power[i][t - 1])
            };
            if let Some(prior) = prior_p {
                let jump_up: f64 = members
                    .iter()
                    .filter(|&&g| {
                        operating.unit_states[g]
                            .transitions(&values.controls.commitment[g], t)
                            .0
                    })
                    .map(|&g| operating.units[g][t].power.min)
                    .sum();
                let jump_down: f64 = members
                    .iter()
                    .filter(|&&g| {
                        operating.unit_states[g]
                            .transitions(&values.controls.commitment[g], t)
                            .1
                    })
                    .map(|&g| operating.units[g][t].stopping_power_min)
                    .sum();
                result.operating_limits = result.operating_limits.max(violation(
                    values.plant_power[i][t] - prior,
                    limits
                        .power_change
                        .down
                        .map_or(f64::NEG_INFINITY, |x| -x - jump_down),
                    limits
                        .power_change
                        .up
                        .map_or(f64::INFINITY, |x| x + jump_up),
                    p_scale,
                ));
            }
        }
    }
    for rule in &topology.exclusions {
        for t in 0..case.intervals() {
            if rule
                .iter()
                .filter(|group| group.iter().any(|&g| values.controls.commitment[g][t]))
                .count()
                > 1
            {
                result.operating_limits = f64::INFINITY;
            }
        }
    }
    let finite = schedule
        .storage
        .iter()
        .chain(&schedule.unit_flow)
        .chain(&schedule.unit_power)
        .chain(&schedule.unit_head)
        .chain(&schedule.head)
        .chain(&schedule.tunnel_flow)
        .chain(&schedule.tunnel_opening)
        .chain(&schedule.river_storage)
        .chain(&schedule.river_withdrawal)
        .chain(&schedule.river_arrival_volume)
        .chain(&schedule.river_release)
        .chain(&schedule.river_opening)
        .all(|row| row.iter().all(|v| v.is_finite()));
    result.feasible = finite
        && result.water_balance <= tolerance
        && result.pressure_balance <= HEAD * tolerance
        && result.operating_limits <= tolerance
        && schedule.objective.is_finite();
    result
}

/// Total variation of physical gate positions, with the declared initial position.
impl PreparedProblem<'_> {
    #[cfg(test)]
    pub(crate) fn reconstruct_on_mesh(
        &self,
        controls: &Controls,
        grid: &[f64],
        transport_substeps: usize,
    ) -> Result<Schedule, Error> {
        self.reconstruct_on_mesh_before(controls, grid, transport_substeps, Deadline::default())
    }

    #[cfg(test)]
    pub(crate) fn reconstruct_on_mesh_before(
        &self,
        controls: &Controls,
        grid: &[f64],
        transport_substeps: usize,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        if self.mesh.grid == grid && self.routing.transport_substeps == transport_substeps {
            self.reconstruct_before(controls, deadline)
        } else {
            self.on_mesh_before(grid, transport_substeps, deadline)?
                .reconstruct_before(controls, deadline)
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
            tunnel_opening: controls
                .tunnel_opening
                .iter()
                .enumerate()
                .map(|(e, row)| layout.tunnel(e).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            river_opening: controls
                .river_opening
                .iter()
                .enumerate()
                .map(|(e, row)| river_mesh(e).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
            commitment: controls
                .commitment
                .iter()
                .enumerate()
                .map(|(g, row)| layout.unit_flow(g).hold_row(row))
                .collect::<Result<Vec<_>, _>>()?,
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
        let junctions = trajectory.head[nr..nr + s.junctions.len()].to_vec();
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
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![vec![true; 2]],
            unit_flow: vec![vec![10., 18.]],
            river_withdrawal: vec![],
            river_opening: vec![],
            tunnel_opening: vec![],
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
                        passage: None,
                        minimum_flow: 0.,
                        gate: None,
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
                reserve_capacity: None,
                head_guess: None,
                commitment: vec![vec![true; 2]],
                unit_flow: vec![vec![10.; 2]],
                river_withdrawal: vec![vec![4.5, 13.5]],
                river_opening: vec![vec![1.; 2]],
                tunnel_opening: vec![],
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
