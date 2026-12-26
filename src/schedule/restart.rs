//! Continue a scheduling horizon from independently reconstructed history.

use crate::numerics::accuracy::PHYSICAL;
use crate::{Error, History, PreparedProblem, Schedule, ScheduleCase, SoftTarget};

impl PreparedProblem<'_> {
    /// Continue from an interior operating boundary, using the supplied controls
    /// on their hydraulic grid and at their transport resolution. The executed
    /// prefix becomes storage, release, flow, unit and gate history.
    /// Times remain absolute.
    ///
    /// The source controls must reconstruct a feasible schedule. An arrival
    /// averaging window or priced target cannot straddle the restart boundary.
    /// The new objective measures changes in water value from the restart state.
    pub fn restart_case(&self, schedule: &Schedule, time: f64) -> Result<ScheduleCase, Error> {
        let next = self.remaining_case(schedule, time)?;
        PreparedProblem::new(&next)?;
        Ok(next)
    }

    pub(crate) fn remaining_case(
        &self,
        schedule: &Schedule,
        time: f64,
    ) -> Result<ScheduleCase, Error> {
        let original = self.case();
        let edge = original
            .grid
            .iter()
            .position(|&x| x == time)
            .filter(|&i| i > 0 && i < original.prices.len())
            .ok_or_else(|| {
                Error::Input("restart time must be an interior operating boundary".into())
            })?;
        if schedule.operating_grid != original.grid {
            return Err(Error::Input(
                "restart schedule has a different operating grid".into(),
            ));
        }
        let problem = self.on_time_before(
            &schedule.time,
            schedule.transport_substeps,
            crate::deadline::Deadline::default(),
        )?;
        let controls = problem.held_controls(schedule, &problem.mesh)?;
        let deadline = crate::deadline::Deadline::default();
        let physical = problem.reconstruct_before(&controls, deadline)?;
        if !physical.validation.feasible {
            return Err(Error::Input(
                "restart controls violate physical equations or operating limits".into(),
            ));
        }
        let mesh = &problem.mesh;
        let previous = edge - 1;
        let executed = || original.grid[..=edge].windows(2);
        let mut next = original.clone();
        next.previous_interval_hours = Some(mesh.duration[previous]);
        next.grid.drain(..edge);
        next.prices.drain(..edge);
        for row in next.inflows.values_mut() {
            row.drain(..edge);
        }
        for row in next.commitment.values_mut() {
            row.drain(..edge);
        }
        next.transport_substeps = physical.transport_substeps;

        // Exact history needs the routed release series, rather than hydraulic
        // cell averages, because a delayed inflow can change inside a cell.
        let columns = problem.routing.physical_columns(&physical);
        let storage_paths = if problem.routing.has_dispersion
            || next.system.reservoirs.iter().any(|r| {
                !r.operation.history.is_empty()
                    || r.operation
                        .level_windows
                        .iter()
                        .any(|w| w.start_time < time && w.end_time > time)
            }) {
            Some(
                problem
                    .routing
                    .storage_paths(&problem.layout, &physical, deadline)?,
            )
        } else {
            None
        };
        if let Some(paths) = &storage_paths
            && problem.storage_path_residual(paths, &mut Vec::new()) > PHYSICAL
        {
            return Err(Error::Input(
                "restart controls violate interior storage or level limits".into(),
            ));
        }
        for (r, reservoir) in next.system.reservoirs.iter_mut().enumerate() {
            let storage = physical.storage[r][problem.layout.node(r).vertices[edge]];
            let bounds = problem.data.operating.reservoirs[r].storage[edge];
            let bounded = storage.clamp(bounds.min, bounds.max);
            // Restart validation uses closed bounds. Normalize arithmetic
            // roundoff at an executed boundary without accepting an excursion.
            let scale = storage
                .abs()
                .max(bounds.min.abs())
                .max(bounds.max.abs())
                .max(1.);
            let roundoff = 64. * f64::EPSILON * scale;
            if (storage - bounded).abs() > roundoff {
                return Err(Error::Input(format!(
                    "{}: executed storage lies outside its bounds at restart",
                    reservoir.name,
                )));
            }
            reservoir.initial_storage = bounded;
            let windows = &mut reservoir.operation.level_windows;
            windows.retain(|w| w.end_time > time);
            let history = &mut reservoir.operation.history;
            if windows.iter().any(|w| w.start_time < time) || !history.is_empty() {
                let known = history.last().unwrap_or(physical.storage[r][0]);
                let (mut times, mut storage) = (vec![original.grid[0]], vec![known]);
                for &(end, volume) in &storage_paths.as_ref().unwrap()[r].vertices {
                    if end > time {
                        break;
                    }
                    if end > *times.last().unwrap() {
                        times.push(end);
                        storage.push(if end == time {
                            reservoir.initial_storage
                        } else {
                            volume
                        });
                    }
                }
                let path = History::line(times, &storage);
                let first = usize::from(!history.is_empty());
                history.times.extend_from_slice(&path.times[first..]);
                history.values.extend(path.values);
            }
        }

        let unit_flow = physical
            .unit_flow
            .iter()
            .enumerate()
            .map(|(g, row)| problem.layout.unit_flow(g).mean_row(row, 0.))
            .collect::<Result<Vec<_>, _>>()?;
        let unit_power = physical
            .unit_power
            .iter()
            .enumerate()
            .map(|(g, row)| {
                problem
                    .layout
                    .plant(problem.data.topology.unit_plants[g])
                    .mean_row(row, 0.)
            })
            .collect::<Result<Vec<_>, _>>()?;
        for (g, unit) in next.system.units.iter_mut().enumerate() {
            let history = &mut unit.operation.history;
            if history.on.is_empty() {
                history.on = history.states().steps_of_state();
            }
            for (t, w) in executed().enumerate() {
                let on = f64::from(controls.commitment[g][t]);
                history.on.hold(w[0], w[1], on);
                history.flow.hold(w[0], w[1], unit_flow[g][t]);
                history.power.hold(w[0], w[1], unit_power[g][t]);
            }
        }

        for (e, tunnel) in next.system.tunnels.iter_mut().enumerate() {
            if tunnel.opening_history.is_empty() {
                let before = original.grid[0] - original.previous_hours();
                let opening = tunnel.opening;
                tunnel
                    .opening_history
                    .hold(before, original.grid[0], opening);
            }
            for (w, &opening) in executed().zip(&controls.tunnel_opening[e]) {
                tunnel.opening_history.hold(w[0], w[1], opening);
            }
        }
        for (r, river) in next.system.rivers.iter_mut().enumerate() {
            let op = &mut river.operation;
            if matches!(op.arrival_policy, crate::ArrivalPolicy::Pointwise) {
                op.arrival_window_grid.clear();
            } else if !op.arrival_window_grid.is_empty() {
                let edge = op
                    .arrival_window_grid
                    .iter()
                    .position(|&x| x == time)
                    .ok_or_else(|| {
                        Error::Input(format!(
                            "restart crosses an arrival window for {}",
                            river.name
                        ))
                    })?;
                op.arrival_window_grid.drain(..edge);
            }
            problem
                .routing
                .record_release_history(r, time, &columns, river)?;
        }

        for (i, rule) in next.flow_requirements.iter_mut().enumerate() {
            if rule.min_volume.is_some() || rule.max_volume.is_some() {
                rule.initial_volume = physical.observed_volume[i][edge];
            }
            rule.volume_windows.retain(|w| w.end_time > time);
            if !rule.history.is_empty()
                || !rule.volume_windows.is_empty()
                || !rule.rolling_ramps.is_empty()
                || !rule.period_ramps.is_empty()
            {
                for (w, &flow) in executed().zip(&physical.observed_flow[i]) {
                    rule.history.hold(w[0], w[1], flow);
                }
            }
        }
        for rule in &next.soft_constraints {
            let (a, b) = assessment_window(&rule.target);
            if a < time && time < b {
                return Err(Error::Input(format!(
                    "restart crosses priced target window {}",
                    rule.name
                )));
            }
        }
        next.soft_constraints
            .retain(|rule| assessment_window(&rule.target).1 > time);
        Ok(next)
    }
}

fn assessment_window(target: &SoftTarget) -> (f64, f64) {
    match target {
        SoftTarget::Storage { time, .. } | SoftTarget::Level { time, .. } => (*time, *time),
        SoftTarget::UnitPower {
            start_time,
            end_time,
            ..
        }
        | SoftTarget::PlantPower {
            start_time,
            end_time,
            ..
        }
        | SoftTarget::UnitDischarge {
            start_time,
            end_time,
            ..
        }
        | SoftTarget::PlantDischarge {
            start_time,
            end_time,
            ..
        }
        | SoftTarget::ObservedFlow {
            start_time,
            end_time,
            ..
        } => (*start_time, *end_time),
    }
}
