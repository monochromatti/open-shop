//! Independent step doubling with unchanged operating decisions.
//!
//! The differences are numerical convergence estimates, not rigorous bounds on
//! continuous-time error. Physical feasibility is checked on the finer replay.

use crate::deadline::Deadline;
use crate::{Error, Schedule, SchedulingProblem};
use serde::{Deserialize, Serialize};

/// Accuracy of hydraulic time integration. Volumes are m³ and levels metres.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct TimeAccuracy {
    /// Absolute storage, river inventory and cumulative-arrival tolerance, m³.
    pub absolute_storage: f64,
    /// Fraction of usable reservoir storage. The smaller of this and the
    /// absolute tolerance is used, with a one-litre rounding allowance.
    pub relative_storage: f64,
    /// Maximum difference in reservoir level, m.
    pub level: f64,
    /// Objective tolerance relative to max(1, abs(original objective)).
    pub relative_objective: f64,
}

impl Default for TimeAccuracy {
    fn default() -> Self {
        Self {
            absolute_storage: 2000.,
            relative_storage: 1e-3,
            level: 1e-2,
            relative_objective: 1e-3,
        }
    }
}
impl TimeAccuracy {
    pub(crate) fn validate(&self) -> Result<(), Error> {
        if [
            self.absolute_storage,
            self.relative_storage,
            self.level,
            self.relative_objective,
        ]
        .iter()
        .any(|v| !v.is_finite() || *v <= 0.)
        {
            return Err(Error::Input(
                "time-integration tolerances must be positive and finite".into(),
            ));
        }
        Ok(())
    }
}

/// Differences between a schedule and independently reconstructed finer steps.
/// Storage and river inventory differences are maxima at common time
/// vertices. Level differences also include the error in interpolating
/// reservoir level between arrival events. Arrival differences compare cumulative
/// volumes. Volumes are m³, levels metres and objective difference is in currency units.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TimeIntegrationError {
    pub storage_difference: Vec<f64>,
    pub level_difference: Vec<f64>,
    pub river_storage_difference: Vec<f64>,
    pub arrival_volume_difference: Vec<f64>,
    pub objective_difference: f64,
    /// Largest normalized error estimate or interior storage-limit residual;
    /// at most one passes. Hydraulic step doubling uses the second-order Richardson factor 4/3. A distributed
    /// transport projection uses factor two, allowing first-order convergence.
    pub normalized_max: f64,
}
impl TimeIntegrationError {
    pub(crate) fn between(
        case: &crate::ScheduleCase,
        coarse: &Schedule,
        fine: &Schedule,
        accuracy: &TimeAccuracy,
    ) -> Result<Self, Error> {
        let common = crate::time_discretization::TimeDiscretization::new(&coarse.grid, &fine.grid)?;
        let s = &case.system;
        let mut error = TimeIntegrationError {
            storage_difference: vec![0.; s.reservoirs.len()],
            level_difference: vec![0.; s.reservoirs.len()],
            river_storage_difference: vec![0.; s.rivers.len()],
            arrival_volume_difference: vec![0.; s.rivers.len()],
            objective_difference: (fine.objective - coarse.objective).abs(),
            normalized_max: 0.,
        };
        for (r, reservoir) in s.reservoirs.iter().enumerate() {
            for (j, &k) in common.vertices.iter().enumerate() {
                let (a, b) = (coarse.storage[r][j], fine.storage[r][k]);
                error.storage_difference[r] = error.storage_difference[r].max((a - b).abs());
                let difference =
                    (reservoir.level.trial_level(a) - reservoir.level.trial_level(b)).abs();
                error.level_difference[r] =
                    error.level_difference[r].max(if difference.is_finite() {
                        difference
                    } else {
                        f64::INFINITY
                    });
            }
            let storage_limit = accuracy.absolute_storage.min(
                1e-3 + accuracy.relative_storage * (reservoir.storage.max - reservoir.storage.min),
            );
            error.normalized_max = error
                .normalized_max
                .max(error.storage_difference[r] / storage_limit)
                .max(error.level_difference[r] / accuracy.level);
        }
        for r in 0..s.rivers.len() {
            let (mut coarse_arrival, mut fine_arrival) = (0., 0.);
            for (j, cells) in common.cells.iter().enumerate() {
                coarse_arrival += coarse.river_arrival_volume[r][j];
                fine_arrival += cells
                    .clone()
                    .map(|k| fine.river_arrival_volume[r][k])
                    .sum::<f64>();
                error.arrival_volume_difference[r] =
                    error.arrival_volume_difference[r].max((coarse_arrival - fine_arrival).abs());
                let k = common.vertices[j + 1];
                let difference = (fine.river_storage[r][k] - coarse.river_storage[r][j + 1]).abs();
                error.river_storage_difference[r] =
                    error.river_storage_difference[r].max(difference);
            }
            error.normalized_max = error
                .normalized_max
                .max(error.river_storage_difference[r] / accuracy.absolute_storage)
                .max(error.arrival_volume_difference[r] / accuracy.absolute_storage);
        }

        error.normalized_max = error.normalized_max.max(
            error.objective_difference
                / (accuracy.relative_objective * coarse.objective.abs().max(1.)),
        );
        error.normalized_max *= if case
            .system
            .rivers
            .iter()
            .all(|r| r.transport.fixed_delay().is_some())
        {
            4. / 3.
        } else {
            2.
        };
        Ok(error)
    }
    pub fn converged(&self) -> bool {
        self.normalized_max.is_finite() && self.normalized_max <= 1.
    }
}

pub(crate) struct TimeRefinement {
    pub transport_defect: f64,
    /// Storage extrema and head interpolation defects not resolved by the mesh.
    pub events: Vec<f64>,
}
impl TimeRefinement {
    pub fn event_grid(&self, grid: &[f64]) -> Vec<f64> {
        let mut refined = grid.to_vec();
        if self.events.is_empty() {
            return refined;
        }
        let mut events = self.events.clone();
        events.sort_unstable_by(f64::total_cmp);
        let mut previous = f64::NEG_INFINITY;
        for time in events {
            let k = grid.partition_point(|&t| t < time);
            if k == 0 || k == grid.len() {
                continue;
            }
            let tolerance = 64. * f64::EPSILON * time.abs().max(1.);
            if time - grid[k - 1] > tolerance
                && grid[k] - time > tolerance
                && time - previous > tolerance
            {
                refined.push(time);
                previous = time;
            }
        }
        refined.sort_unstable_by(f64::total_cmp);
        refined.dedup();
        refined
    }
}

pub(crate) fn refine_transport(substeps: usize) -> Result<usize, Error> {
    substeps
        .checked_mul(2)
        .ok_or_else(|| Error::Solver("transport quadrature cannot be refined further".into()))
}

pub(crate) fn bisect(grid: &[f64]) -> Vec<f64> {
    let mut fine = Vec::with_capacity(2 * grid.len() - 1);
    for w in grid.windows(2) {
        fine.push(w[0]);
        let middle = w[0] + (w[1] - w[0]) / 2.;
        if w[0] < middle && middle < w[1] {
            fine.push(middle);
        }
    }
    fine.push(*grid.last().unwrap());
    fine
}

/// Dörfler marking: bisect cells carrying half the squared local error.
/// Scaling before squaring avoids overflow and leaves the marked set unchanged.
pub(crate) fn bulk_refined_grid(grid: &[f64], defects: &[f64]) -> Vec<f64> {
    let largest = defects.iter().copied().fold(0., f64::max);
    if largest == 0. {
        return grid.to_vec();
    }
    let weights: Vec<_> = defects
        .iter()
        .map(|&d| {
            if largest.is_infinite() {
                if d.is_infinite() { 1. } else { 0. }
            } else {
                (d / largest).powi(2)
            }
        })
        .collect();
    let total: f64 = weights.iter().sum();
    let mut order: Vec<_> = (0..defects.len()).collect();
    order.sort_by(|&a, &b| weights[b].total_cmp(&weights[a]).then(a.cmp(&b)));
    let mut marked = vec![false; defects.len()];
    let mut covered = 0.;
    for k in order {
        if weights[k] == 0. {
            break;
        }
        marked[k] = true;
        covered += weights[k];
        if largest.is_finite() && covered >= total / 2. {
            break;
        }
    }
    let mut fine = Vec::with_capacity(grid.len() + marked.iter().filter(|&&m| m).count());
    for (k, w) in grid.windows(2).enumerate() {
        fine.push(w[0]);
        let middle = w[0] + (w[1] - w[0]) / 2.;
        if marked[k] && w[0] < middle && middle < w[1] {
            fine.push(middle);
        }
    }
    fine.push(*grid.last().unwrap());
    fine
}

impl SchedulingProblem<'_> {
    /// Maximum normalized violation of storage and level restrictions
    /// over the represented continuous storage path, not just mesh vertices.
    pub(crate) fn storage_path_residual(
        &self,
        paths: &[crate::river::StoragePath],
        events: &mut Vec<f64>,
    ) -> f64 {
        let mut excess = self.level_windows.path_residual(self.case(), paths, events);
        for (r, path) in paths.iter().enumerate() {
            let reservoir = &self.case().system.reservoirs[r];
            let scale = (reservoir.storage.max - reservoir.storage.min).max(1.);
            for (t, cell) in path.cells.iter().enumerate() {
                let bounds = self.operating.reservoirs[r].interval_storage[self.mesh.interval[t]];
                let lower = (bounds.min - cell.minimum.1).max(0.) / scale;
                let upper = (cell.maximum.1 - bounds.max).max(0.) / scale;
                excess = excess.max(lower).max(upper);
                // A violated interior extremum is a natural new integration vertex.
                if lower > 1e-7 {
                    events.push(cell.minimum.0);
                }
                if upper > 1e-7 {
                    events.push(cell.maximum.0);
                }
            }
        }
        excess
    }

    /// The temporal water path is quadratic between known arrival events.
    /// Test its interpolation error and storage bounds without extra pressure
    /// solves or any new optimization state.
    pub(crate) fn storage_path_error(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
        error: &mut TimeIntegrationError,
        events: &mut Vec<f64>,
        deadline: Deadline,
    ) -> Result<f64, Error> {
        let paths = self
            .routing
            .storage_paths(self.case(), &self.mesh, schedule, deadline)?;
        let excess = self.storage_path_residual(&paths, events);
        for (r, path) in paths.iter().enumerate() {
            let reservoir = &self.case().system.reservoirs[r];
            let slope = match &reservoir.level {
                crate::StorageCurve::Polynomial {
                    reference_volume,
                    slope,
                    curvature,
                    ..
                } => [reservoir.storage.min, reservoir.storage.max]
                    .into_iter()
                    .map(|v| (slope + 2. * curvature * (v - reference_volume)).abs())
                    .fold(0., f64::max),
                crate::StorageCurve::Table(c) => c
                    .coordinates()
                    .windows(2)
                    .zip(c.values().windows(2))
                    .map(|(x, y)| ((y[1] - y[0]) / (x[1] - x[0])).abs())
                    .fold(0., f64::max),
            };
            // The physical volume path has just been evaluated analytically.
            // Its linear interpolant is used for head integration only.
            for cell in &path.cells {
                let (time, dv) = cell.interpolation_error;
                let dz = dv * slope;
                if !dz.is_finite() {
                    return Err(Error::Solver("nonfinite storage-path head error".into()));
                }
                if dz > accuracy.level {
                    events.push(time);
                }
                error.level_difference[r] = error.level_difference[r].max(dz);
                error.normalized_max = error.normalized_max.max(dz / accuracy.level);
            }
        }
        // A bound excursion is a physical defect, even when its magnitude
        // is small relative to the discretization tolerances.
        error.normalized_max = error.normalized_max.max(excess / 1e-7);
        Ok(excess)
    }
}

impl SchedulingProblem<'_> {
    /// Two half steps start from each represented storage state. This locates
    /// local integration error without propagating earlier state errors through
    /// every later cell. Whole-horizon replay determines numerical acceptance.
    pub(crate) fn hydraulic_defects(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
    ) -> Result<Vec<f64>, Error> {
        let grid = bisect(&schedule.grid);
        let fine = self.on_mesh_before(&grid, schedule.transport_substeps, deadline)?;
        let controls = schedule.controls()?;
        let point = crate::commitment::Proposal::from_schedule(self, schedule)?;
        let initial = point.on_grid(&grid)?;
        let s = &self.case().system;
        let nt = grid.len() - 1;
        let base: Vec<_> = initial
            .flow
            .iter()
            .flatten()
            .copied()
            .chain(initial.tunnel_flow.iter().flatten().copied())
            .chain(
                fine.routing
                    .outlets
                    .iter()
                    .flat_map(|&e| initial.river_withdrawal[e].iter().copied()),
            )
            .collect();
        let mut columns = base.clone();
        let cells = crate::time_discretization::TimeDiscretization::new(&schedule.grid, &grid)?;
        let mut defects = vec![0.; schedule.grid.len() - 1];
        for (t, children) in cells.cells.iter().enumerate() {
            deadline.check()?;
            let mut previous: Vec<_> = schedule.storage.iter().map(|row| row[t]).collect();
            let mut energy = 0.;
            for k in children.clone() {
                let state = match crate::hydraulics::hydraulic_step(
                    &fine,
                    &controls,
                    k,
                    &previous,
                    3600. * fine.mesh.dt[k],
                    &columns,
                    None,
                ) {
                    Ok(state) => state,
                    Err(Error::Solver(_)) => {
                        defects[t] = f64::INFINITY;
                        break;
                    }
                    Err(error) => return Err(error),
                };
                for (g, u) in s.units.iter().enumerate() {
                    let head =
                        crate::hydraulics::machine_head(&fine, g, &state.head, &state.unit_flow);
                    energy += u.mode.power_sign()
                        * u.trial_power(state.unit_flow[g], head)
                        * fine.mesh.dt[k];
                    columns[g * nt + k] = state.unit_flow[g];
                }
                for e in 0..s.tunnels.len() {
                    columns[(s.units.len() + e) * nt + k] = state.tunnel_flow[e];
                }
                for j in 0..fine.routing.outlets.len() {
                    columns[(s.units.len() + s.tunnels.len() + j) * nt + k] =
                        state.river_withdrawal[j];
                }
                // A changing emitted flux can affect distant arrivals even
                // when its local storage defect is small.
                for i in (k..fine.routing.primary_columns).step_by(nt) {
                    let volume = 3600. * fine.mesh.dt[k] * (columns[i] - base[i]).abs();
                    defects[t] = defects[t].max(volume / (accuracy.absolute_storage / 10.));
                }
                previous = state.storage;
            }
            // Only these two intervals can have changed in the local solve.
            for k in children.clone() {
                for i in (k..fine.routing.primary_columns).step_by(nt) {
                    columns[i] = base[i];
                }
            }
            if defects[t].is_infinite() {
                continue;
            }
            for (r, reservoir) in s.reservoirs.iter().enumerate() {
                let difference = (previous[r] - schedule.storage[r][t + 1]).abs();
                let level = (reservoir.level.trial_level(previous[r])
                    - reservoir.level.trial_level(schedule.storage[r][t + 1]))
                .abs();
                let limit = accuracy.absolute_storage.min(
                    1e-3 + accuracy.relative_storage
                        * (reservoir.storage.max - reservoir.storage.min),
                );
                defects[t] = defects[t]
                    .max(difference / limit)
                    .max(if level.is_finite() {
                        level / accuracy.level
                    } else {
                        f64::INFINITY
                    });
            }
            let original: f64 = s
                .units
                .iter()
                .enumerate()
                .map(|(g, u)| u.mode.power_sign() * schedule.unit_power[g][t])
                .sum();
            let objective = ((energy - original * cells.duration[t])
                * self.case().prices[self.mesh.interval[t]])
                .abs();
            defects[t] = defects[t].max(if objective.is_finite() {
                objective / (accuracy.relative_objective * schedule.objective.abs().max(1.))
            } else {
                f64::INFINITY
            });
        }
        Ok(defects)
    }

    /// Reconstruct a schedule with bisected hydraulic cells, holding the
    /// original commitments, discharges and gate positions. Distributed
    /// transport quadrature is refined both with and independently of these cells.
    /// The returned schedule has independently checked physical residuals.
    /// Its feasibility and the returned error's convergence are separate checks.
    /// Neither check establishes global optimality or a continuous-time bound.
    pub fn validate_replay(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
    ) -> Result<(Schedule, TimeIntegrationError), Error> {
        let (fine, error, _) = self.replay_before(schedule, accuracy, Deadline::default())?;
        Ok((fine, error))
    }

    // Preserve the separately measured transport defect and unresolved storage
    // events to choose the next refinement without replaying again.
    pub(crate) fn replay_before(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
    ) -> Result<(Schedule, TimeIntegrationError, TimeRefinement), Error> {
        accuracy.validate()?;
        deadline.check()?;
        let mesh =
            crate::time_discretization::TimeDiscretization::new(&self.case().grid, &schedule.grid)?;
        let s = &self.case().system;
        if schedule.operating_grid != self.case().grid
            || schedule.storage.len() != s.reservoirs.len()
            || schedule.river_storage.len() != s.rivers.len()
            || schedule.river_arrival_volume.len() != s.rivers.len()
            || schedule
                .river_arrival_volume
                .iter()
                .any(|row| row.len() != mesh.dt.len() || row.iter().any(|v| !v.is_finite()))
            || schedule.tunnel_flow.len() != s.tunnels.len()
            || schedule.river_withdrawal.len() != s.rivers.len()
            || schedule
                .unit_flow
                .iter()
                .chain(&schedule.tunnel_flow)
                .chain(&schedule.river_withdrawal)
                .any(|row| row.len() != mesh.dt.len() || row.iter().any(|x| !x.is_finite()))
            || schedule.transport_substeps == 0
            || schedule
                .storage
                .iter()
                .chain(&schedule.river_storage)
                .any(|row| row.len() != mesh.grid.len() || row.iter().any(|x| !x.is_finite()))
            || !schedule.objective.is_finite()
        {
            return Err(Error::Input("replay requires finite storages, flows, river inventories and objective on the schedule grid".into()));
        }
        let grid = bisect(&schedule.grid);
        if grid == schedule.grid {
            return Err(Error::Solver(
                "hydraulic time grid cannot be refined further in floating-point arithmetic".into(),
            ));
        }
        let controls = self.held_controls(schedule, &mesh)?;
        let problem = self.on_mesh_before(&grid, schedule.transport_substeps, deadline)?;
        let mut replay = problem.reconstruct_before(&controls, deadline)?;
        let mut error = TimeIntegrationError::between(self.case(), schedule, &replay, accuracy)?;
        let mut refinement = TimeRefinement {
            transport_defect: 0.,
            events: Vec::new(),
        };
        if self.routing.has_dispersion {
            let coarse = if self.mesh.grid == schedule.grid
                && self.routing.transport_substeps == schedule.transport_substeps
            {
                None
            } else {
                Some(self.on_mesh_before(&schedule.grid, schedule.transport_substeps, deadline)?)
            };
            let excess = problem.storage_path_error(
                &replay,
                accuracy,
                &mut error,
                &mut refinement.events,
                deadline,
            )?;
            replay.validation.operating_limits = replay.validation.operating_limits.max(excess);
            replay.validation.feasible &= excess <= 1e-7;
            // Isolate the quadrature error from hydraulic-state error.
            let transport = self
                .on_mesh_before(
                    &schedule.grid,
                    refine_transport(schedule.transport_substeps)?,
                    deadline,
                )?
                .reconstruct_before(&controls, deadline)?;
            let mut transport_error =
                TimeIntegrationError::between(self.case(), schedule, &transport, accuracy)?;
            coarse.as_ref().unwrap_or(self).storage_path_error(
                schedule,
                accuracy,
                &mut transport_error,
                &mut refinement.events,
                deadline,
            )?;
            refinement.transport_defect = transport_error.normalized_max;
            for (a, b) in error
                .storage_difference
                .iter_mut()
                .zip(transport_error.storage_difference)
            {
                *a = a.max(b);
            }
            for (a, b) in error
                .level_difference
                .iter_mut()
                .zip(transport_error.level_difference)
            {
                *a = a.max(b);
            }
            for (a, b) in error
                .river_storage_difference
                .iter_mut()
                .zip(transport_error.river_storage_difference)
            {
                *a = a.max(b);
            }
            for (a, b) in error
                .arrival_volume_difference
                .iter_mut()
                .zip(transport_error.arrival_volume_difference)
            {
                *a = a.max(b);
            }
            error.objective_difference = error
                .objective_difference
                .max(transport_error.objective_difference);
            error.normalized_max = error.normalized_max.max(transport_error.normalized_max);
        }
        deadline.check()?;
        Ok((replay, error, refinement))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::*;

    #[test]
    fn exact_stationary_replay_and_invalid_numerical_inputs() {
        let system = HydroSystem {
            reservoirs: vec![Reservoir {
                name: "Lake".into(),
                storage: Bounds::new(0., 1000.),
                initial_storage: 500.,
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 0.,
                    curvature: 0.,
                },
                water_value: 0.,
                operation: Default::default(),
            }],
            ..Default::default()
        };
        let case = ScheduleCase::new(system, vec![0., 0.5, 2.], vec![50., 100.]);
        let problem = SchedulingProblem::new(&case).unwrap();
        let controls = Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![],
            unit_flow: vec![],
            river_opening: vec![],
            tunnel_opening: vec![],
        };
        let schedule = problem.reconstruct(&controls).unwrap();
        let (fine, error) = problem
            .validate_replay(&schedule, &TimeAccuracy::default())
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        assert_eq!(error.storage_difference, vec![0.]);
        assert_eq!(error.level_difference, vec![0.]);
        assert_eq!(error.objective_difference, 0.);
        let expired = Deadline::after(std::time::Instant::now(), 0.);
        assert!(matches!(
            problem.replay_before(&schedule, &TimeAccuracy::default(), expired),
            Err(Error::Solver(_))
        ));
        for value in [0., -1., f64::NAN, f64::INFINITY] {
            let accuracy = TimeAccuracy {
                level: value,
                ..Default::default()
            };
            assert!(matches!(
                problem.validate_replay(&schedule, &accuracy),
                Err(Error::Input(_))
            ));
        }
        let mut invalid = schedule.clone();
        invalid.storage[0].pop();
        assert!(matches!(
            problem.validate_replay(&invalid, &TimeAccuracy::default()),
            Err(Error::Input(_))
        ));
        let mut invalid = schedule;
        invalid.storage[0][1] = f64::NAN;
        assert!(matches!(
            problem.validate_replay(&invalid, &TimeAccuracy::default()),
            Err(Error::Input(_))
        ));
    }
}
