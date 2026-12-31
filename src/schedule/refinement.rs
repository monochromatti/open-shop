//! Independent step doubling with unchanged operating decisions.
//!
//! The differences are numerical convergence estimates, not rigorous bounds on
//! continuous-time error. Physical feasibility is checked on the finer replay.
//!
//! Both steps can miss the same short spill: a lake that falls below a crest
//! early in a step has a mean level below it. So the discharge at the mean level
//! is also compared with its mean over the level path of the step.

use crate::numerics::accuracy::PHYSICAL;
use crate::{Error, PreparedProblem, Schedule, Validation};
use crate::{
    deadline::Deadline,
    model::{Fall, PreparedTunnel, time_layout::TimeSteps},
    numerics::time_grid::bisect,
    operation::{
        breaches::{Breaches, Subject},
        points::{OperatingPoints, OperatingRanges},
    },
};
use serde::{Deserialize, Serialize};

pub(super) enum ReplayMode {
    Refine,
    /// Return to the caller to change controls when finer replay violates a limit.
    UntilViolation,
}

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
    /// Largest difference in the storage of a reservoir, m³.
    pub(crate) fn storage_limit(&self, reservoir: &crate::Reservoir) -> f64 {
        let range = reservoir.storage.max - reservoir.storage.min;
        self.absolute_storage
            .min(1e-3 + self.relative_storage * range)
    }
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

/// Outcome of a replay of the same controls on finer time steps.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Replay {
    /// Errors on the finer steps.
    pub validation: Validation,
    /// Differences that the finer steps made.
    pub time_error: TimeIntegrationError,
}
impl Replay {
    pub fn passed(&self) -> bool {
        self.validation.feasible && self.time_error.converged()
    }
}

impl TimeIntegrationError {
    pub(crate) fn between(
        case: &crate::ScheduleCase,
        coarse: &Schedule,
        fine: &Schedule,
        accuracy: &TimeAccuracy,
        projected_transport: bool,
    ) -> Result<Self, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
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
            let common = TimeDiscretization::new(coarse.time.node(r), fine.time.node(r))?;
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
            error.normalized_max = error
                .normalized_max
                .max(error.storage_difference[r] / accuracy.storage_limit(reservoir))
                .max(error.level_difference[r] / accuracy.level);
        }
        for r in 0..s.rivers.len() {
            let a = coarse.time.river_arrival(r);
            let b = fine.time.river_arrival(r);
            // For terminal observations a local partition can be coarser than
            // the old common observation grid. Operating vertices remain shared.
            let common = if TimeDiscretization::new(a, b).is_ok() {
                a
            } else {
                &case.grid
            };
            let am = TimeDiscretization::new(common, a)?;
            let bm = TimeDiscretization::new(common, b)?;
            let (mut va, mut vb) = (0., 0.);
            for (j, (ac, bc)) in am.cells.iter().zip(&bm.cells).enumerate() {
                va += coarse.river_arrival_volume[r][ac.clone()]
                    .iter()
                    .sum::<f64>();
                vb += fine.river_arrival_volume[r][bc.clone()].iter().sum::<f64>();
                error.arrival_volume_difference[r] =
                    error.arrival_volume_difference[r].max((va - vb).abs());
                let difference = (coarse.river_storage[r][am.vertices[j + 1]]
                    - fine.river_storage[r][bm.vertices[j + 1]])
                    .abs();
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
        error.normalized_max *= if projected_transport { 2. } else { 4. / 3. };
        Ok(error)
    }
    fn include(&mut self, other: Self) {
        for (out, values) in [
            (&mut self.storage_difference, other.storage_difference),
            (&mut self.level_difference, other.level_difference),
            (
                &mut self.river_storage_difference,
                other.river_storage_difference,
            ),
            (
                &mut self.arrival_volume_difference,
                other.arrival_volume_difference,
            ),
        ] {
            for (a, b) in out.iter_mut().zip(values) {
                *a = a.max(b);
            }
        }
        self.objective_difference = self.objective_difference.max(other.objective_difference);
        self.normalized_max = self.normalized_max.max(other.normalized_max);
    }

    pub fn converged(&self) -> bool {
        self.normalized_max.is_finite() && self.normalized_max <= 1.
    }
}

/// A schedule replayed on finer time steps with the same controls.
pub(crate) struct Replayed {
    pub finer: Schedule,
    pub time_error: TimeIntegrationError,
    pub refinement: TimeRefinement,
}
impl Replayed {
    /// The outcome that a schedule records.
    pub fn replay(&self) -> Replay {
        Replay {
            validation: self.finer.validation.clone(),
            time_error: self.time_error.clone(),
        }
    }
}

pub(crate) struct TimeRefinement {
    pub hydraulic_defect: f64,
    pub transport_defect: f64,
    /// Storage extrema and head interpolation defects not resolved by the mesh.
    pub events: Vec<(usize, f64)>,
    /// Head-dependent ranges on the finer steps, if that trajectory exceeds a limit.
    pub ranges: Option<OperatingRanges>,
}
impl TimeRefinement {
    /// The trajectory changes by less than its accuracy on finer steps, and
    /// no storage extremum lies between them.
    pub fn resolved(&self) -> bool {
        self.hydraulic_defect <= 1. && self.transport_defect <= 1. && self.events.is_empty()
    }
    pub fn event_grids(
        &self,
        layout: &crate::model::time_layout::HydraulicLayout,
        grids: &[Vec<f64>],
        minimum_spacing: f64,
    ) -> Vec<Vec<f64>> {
        grids
            .iter()
            .enumerate()
            .map(|(c, grid)| {
                self.event_grid(
                    grid,
                    self.events
                        .iter()
                        .filter_map(|&(r, t)| {
                            (layout.components.component(r) == Some(c)).then_some(t)
                        })
                        .collect(),
                    minimum_spacing,
                )
            })
            .collect()
    }
    fn event_grid(&self, grid: &[f64], mut events: Vec<f64>, minimum_spacing: f64) -> Vec<f64> {
        let mut refined = grid.to_vec();
        events.sort_unstable_by(f64::total_cmp);
        let mut previous = f64::NEG_INFINITY;
        for time in events {
            let k = grid.partition_point(|&t| t < time);
            if k == 0 || k == grid.len() {
                continue;
            }
            let tolerance = (64. * f64::EPSILON * time.abs().max(1.)).max(minimum_spacing);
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
        .ok_or_else(|| Error::NoSolution("transport quadrature cannot be refined further".into()))
}

impl PreparedProblem<'_> {
    /// Maximum normalized violation of storage and level restrictions
    /// over the represented continuous storage path, not just mesh vertices.
    pub(crate) fn storage_path_residual(
        &self,
        paths: &[crate::river::StoragePath],
        events: &mut Vec<(usize, f64)>,
        seen: &mut Breaches,
    ) -> f64 {
        let windows = &self.level_windows;
        let mut excess = windows.path_residual(self.case(), paths, events, seen);
        for (r, path) in paths.iter().enumerate() {
            let reservoir = &self.case().system.reservoirs[r];
            let scale = (reservoir.storage.max - reservoir.storage.min).max(1.);
            for (t, cell) in path.cells.iter().enumerate() {
                let bounds = self.data.operating.reservoirs[r].interval_storage
                    [self.layout.node(r).interval[t]];
                let mut outside = |(time, volume), range| {
                    seen.outside(Subject::Volume(r), time, volume, range, scale)
                };
                let lower = outside(cell.minimum, crate::Bounds::new(bounds.min, f64::INFINITY));
                let upper = outside(
                    cell.maximum,
                    crate::Bounds::new(f64::NEG_INFINITY, bounds.max),
                );
                excess = excess.max(lower).max(upper);
                // A violated interior extremum is a natural new integration vertex.
                if lower > PHYSICAL {
                    events.push((r, cell.minimum.0));
                }
                if upper > PHYSICAL {
                    events.push((r, cell.maximum.0));
                }
            }
        }
        excess
    }

    /// The temporal water path is polynomial between known arrival events.
    /// Test its interpolation error and storage bounds without extra pressure
    /// solves or any new optimization state.
    pub(crate) fn storage_path_error(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
        error: &mut TimeIntegrationError,
        events: &mut Vec<(usize, f64)>,
        deadline: Deadline,
    ) -> Result<f64, Error> {
        let paths = self
            .routing
            .storage_paths(&self.layout, schedule, deadline)?;
        let excess = self.storage_path_residual(&paths, events, &mut Breaches::ignored());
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
            // Only chord integration contributes an interpolation error.
            for cell in &path.cells {
                let (time, dv) = cell.interpolation_error;
                let dz = dv * slope;
                if !dz.is_finite() {
                    return Err(Error::Numerical("nonfinite storage-path head error".into()));
                }
                if dz > accuracy.level {
                    events.push((r, time));
                }
                error.level_difference[r] = error.level_difference[r].max(dz);
                error.normalized_max = error.normalized_max.max(dz / accuracy.level);
            }
        }
        // A bound excursion is a physical defect, even when its magnitude
        // is small relative to the discretization tolerances.
        error.normalized_max = error.normalized_max.max(excess / PHYSICAL);
        Ok(excess)
    }
}

impl PreparedProblem<'_> {
    /// Volume that free falls release beyond their discharge at the mean level
    /// of a step. With the volume `V` linear in the step of length `T`,
    ///
    /// ```text
    ///   ∫ D(V(t)) dt − T D(V̄) ≈ T (D(V₀) − 2 D(V̄) + D(V₁)) / 6      Simpson
    /// ```
    fn fall_error(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
        error: &mut TimeIntegrationError,
        events: &mut Vec<(usize, f64)>,
    ) {
        for (e, tunnel) in self.data.topology.tunnels.iter().enumerate() {
            let PreparedTunnel::Fall(Fall { source, .. }) = tunnel else {
                continue;
            };
            let Some(reservoir) = self.case().system.reservoirs.get(*source) else {
                continue;
            };
            let mesh = self.layout.node(*source);
            for (t, ends) in schedule.storage[*source].windows(2).enumerate() {
                let start = mesh.grid[t];
                let opening = schedule.tunnel_opening[e][self.layout.tunnel(e).cell_at(start)];
                let Some(law) = tunnel.law(opening) else {
                    continue;
                };
                let discharge = |v: f64| law.discharge(|_| reservoir.level.trial_level(v));
                let (first, last) = (discharge(ends[0]), discharge(ends[1]));
                let bend = first - 2. * discharge((ends[0] + ends[1]) / 2.) + last;
                let missed =
                    3600. * mesh.dt[t] * bend.abs() / 6. / accuracy.storage_limit(reservoir);
                if missed > 1. {
                    events.push((*source, start + mesh.dt[t] / 2.));
                }
                error.normalized_max = error.normalized_max.max(missed);
            }
        }
    }

    /// Mark the cells that contribute most to the estimated integration error.
    /// Restart the coarse steps from the fine trajectory to separate local
    /// integration error from errors propagated out of earlier steps.
    pub(crate) fn refined_components(
        &self,
        coarse: &Schedule,
        fine: &Schedule,
        accuracy: &TimeAccuracy,
        hydraulic_defect: f64,
        deadline: Deadline,
    ) -> Result<Vec<Vec<f64>>, Error> {
        use crate::numerics::time_grid::TimeDiscretization;
        let grids = coarse.time.steps().components;
        let mut defects = self.local_time_defects(fine, accuracy, deadline)?;
        for g in 0..self.case().system.units.len() {
            // Compare energy on the coarser partition. This is that of `fine`
            // where common steps divide the operating intervals.
            let (old, new) = (coarse.time.unit_power(g), fine.time.unit_power(g));
            let shared = if old.len() <= new.len() { old } else { new };
            let mesh = TimeDiscretization::new(shared, new)?;
            let before = TimeDiscretization::new(shared, old)?;
            let [a, b] = self.data.topology.plant_of(g).ends;
            let components = [a, b].map(|n| self.layout.components.component(n));
            for (t, cells) in mesh.cells.iter().enumerate() {
                let energy: f64 = cells
                    .clone()
                    .map(|k| fine.unit_power[g][k] * mesh.dt[k])
                    .sum();
                let old: f64 = before.cells[t]
                    .clone()
                    .map(|k| coarse.unit_power[g][k] * before.dt[k])
                    .sum();
                let j = self.layout.operating.cell_at(mesh.grid[cells.start]);
                let defect = ((energy - old) * self.data.operating.prices[j]).abs()
                    / (accuracy.relative_objective * coarse.objective.abs().max(1.));
                for c in components.into_iter().flatten() {
                    let k = grids[c]
                        .partition_point(|&x| x <= mesh.grid[cells.start])
                        .saturating_sub(1)
                        .min(defects[c].len() - 1);
                    defects[c][k] = defects[c][k].max(defect);
                }
            }
        }
        let subdivisions = subdivisions(&defects, hydraulic_defect);
        Ok(grids
            .iter()
            .zip(subdivisions)
            .map(|(grid, parts)| {
                let mut out = Vec::with_capacity(parts.iter().sum::<usize>() + 1);
                for (t, w) in grid.windows(2).enumerate() {
                    out.push(w[0]);
                    for i in 1..parts[t] {
                        let point = w[0] + (w[1] - w[0]) * (i as f64 / parts[t] as f64);
                        if point > *out.last().unwrap() && point < w[1] {
                            out.push(point);
                        }
                    }
                }
                out.push(*grid.last().unwrap());
                out
            })
            .collect())
    }

    pub(crate) fn next_steps(
        &self,
        coarse: &Schedule,
        replayed: Option<&Replayed>,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
    ) -> Result<TimeSteps, Error> {
        let old = coarse.time.steps();
        let mut next = old.clone();
        if let Some(replayed) = replayed {
            let refinement = &replayed.refinement;
            let minimum_spacing = {
                // Two rounded endpoint volumes enter ΔV/(3600·Δt).
                // Allow for both roundoff terms and a replay bisection.
                let volume = self
                    .case()
                    .system
                    .reservoirs
                    .iter()
                    .map(|r| r.storage.max.abs().max(r.storage.min.abs()))
                    .fold(0., f64::max);
                4. * f64::EPSILON * volume / (3600. * PHYSICAL)
            };
            // Each defect has its own remedy. Apply all in one round, because
            // a new partition can require another dispatch.
            next.components =
                refinement.event_grids(&self.layout, &old.components, minimum_spacing);
            let resolved = next == old && refinement.transport_defect <= 1.;
            if refinement.transport_defect > 1. {
                next.transport_substeps = refine_transport(old.transport_substeps)?;
            }
            if refinement.hydraulic_defect > 1. || resolved {
                let split = self.refined_components(
                    coarse,
                    &replayed.finer,
                    accuracy,
                    refinement.hydraulic_defect,
                    deadline,
                )?;
                for (grid, split) in next.components.iter_mut().zip(split) {
                    grid.extend(split);
                    grid.sort_unstable_by(f64::total_cmp);
                    // An event close to a new vertex is already resolved.
                    grid.dedup_by(|b, a| *b - *a <= minimum_spacing);
                }
            }
        }
        if next == old {
            next.components = old.components.iter().map(|g| bisect(g)).collect();
        }
        Ok(next)
    }

    /// Rejected implicit steps reduce the step size only in their pressure
    /// system. This follows the usual adaptive time-stepping rule: a failed
    /// nonlinear time solve is not an operating infeasibility.
    pub(crate) fn reconstruct_refining(
        &self,
        controls: &crate::Controls,
        mut steps: TimeSteps,
        deadline: Deadline,
    ) -> Result<(PreparedProblem<'_>, Schedule), Error> {
        // An inconsistent pressure equation cannot be repaired by indefinitely
        // halving time steps. Bound the number of rejections independently of
        // the requested time accuracy (also for unbudgeted public replay).
        let mut rejected = vec![0; steps.components.len()];
        loop {
            deadline.check()?;
            let problem = self.on_steps(&steps, deadline)?;
            match problem.reconstruct_before(controls, deadline) {
                Ok(schedule) => return Ok((problem, schedule)),
                Err(error @ Error::HydraulicStep { component, .. }) => {
                    let Some(grid) = steps.components.get_mut(component) else {
                        return Err(error);
                    };
                    rejected[component] += 1;
                    if rejected[component] > 6 {
                        return Err(error);
                    }
                    let refined = bisect(grid);
                    if *grid == refined {
                        return Err(error);
                    }
                    *grid = refined;
                }
                Err(error) => return Err(error),
            }
        }
    }

    /// Resolve the time discretization of a supplied schedule before using
    /// it to initialize the nonlinear optimization. No control is adjusted.
    pub(crate) fn resolve_controls(
        &self,
        schedule: Schedule,
        controls: &crate::Controls,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
    ) -> Result<Schedule, Error> {
        self.integrate_controls(schedule, controls, accuracy, deadline, ReplayMode::Refine)
    }

    pub(super) fn integrate_controls(
        &self,
        mut schedule: Schedule,
        controls: &crate::Controls,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
        mode: ReplayMode,
    ) -> Result<Schedule, Error> {
        let mut problem = None;
        if schedule.time != self.time {
            problem = match self.on_time(&schedule.time, deadline) {
                Err(Error::TimeLimit) => return Ok(schedule),
                prepared => Some(prepared?),
            };
        }
        loop {
            if deadline.check().is_err() {
                return Ok(schedule);
            }
            let current = problem.as_ref().unwrap_or(self);
            let steps = match current.replay_before(&schedule, accuracy, deadline) {
                Ok(replayed) => {
                    let replay = schedule.replay.insert(replayed.replay());
                    let violated = !replay.validation.feasible;
                    if replay.time_error.converged()
                        || violated && matches!(mode, ReplayMode::UntilViolation)
                    {
                        return Ok(schedule);
                    }
                    match current.next_steps(&schedule, Some(&replayed), accuracy, deadline) {
                        Ok(steps) => steps,
                        Err(error) if error.failed_attempt() && deadline.check().is_err() => {
                            return Ok(schedule);
                        }
                        Err(error) => return Err(error),
                    }
                }
                Err(Error::HydraulicStep { component, .. }) => {
                    let mut steps = schedule.time.steps();
                    let Some(grid) = steps.components.get_mut(component) else {
                        return Ok(schedule);
                    };
                    *grid = bisect(grid);
                    steps
                }
                Err(error) if error.failed_attempt() => return Ok(schedule),
                Err(error) => return Err(error),
            };
            if steps == schedule.time.steps() {
                return Ok(schedule);
            }
            match self.reconstruct_refining(controls, steps, deadline) {
                Ok((p, next)) => {
                    problem = Some(p);
                    schedule = next;
                }
                Err(error) if error.failed_replay() => return Ok(schedule),
                Err(error) => return Err(error),
            }
        }
    }

    /// Reconstruct controls on the given time steps and replay the result on finer
    /// ones, so that [`Schedule::is_verified`] tells whether it passed both.
    pub fn verify(
        &self,
        controls: &crate::Controls,
        time: &crate::ScheduleTime,
        accuracy: &TimeAccuracy,
    ) -> Result<Schedule, Error> {
        let problem = self.on_time(time, Deadline::default())?;
        let schedule = problem.reconstruct(controls)?;
        let (fine, time_error) = self.validate_replay(&schedule, accuracy)?;
        let validation = fine.validation;
        Ok(Schedule {
            replay: Some(Replay {
                validation,
                time_error,
            }),
            ..schedule
        })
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
        let replayed = self.replay_before(schedule, accuracy, Deadline::default())?;
        Ok((replayed.finer, replayed.time_error))
    }

    // Preserve the separately measured transport defect and unresolved storage
    // events to choose the next refinement without replaying again.
    pub(crate) fn replay_before(
        &self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
        deadline: Deadline,
    ) -> Result<Replayed, Error> {
        accuracy.validate()?;
        deadline.check()?;
        let s = &self.case().system;
        if schedule.operating_grid != self.case().grid
            || schedule.storage.len() != s.reservoirs.len()
            || schedule.river_storage.len() != s.rivers.len()
            || schedule.tunnel_flow.len() != s.tunnels.len()
            || schedule.unit_flow.len() != s.units.len()
            || !schedule.objective.is_finite()
            || schedule
                .storage
                .iter()
                .chain(&schedule.river_storage)
                .chain(&schedule.river_arrival_volume)
                .chain(&schedule.unit_flow)
                .chain(&schedule.tunnel_flow)
                .chain(&schedule.river_withdrawal)
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(Error::Input(
                "replay requires finite storages, flows and objective matching the case".into(),
            ));
        }
        // This also checks the time steps, which are used below.
        let controls = self.held_controls(schedule)?;
        let mut finer = schedule.time.steps();
        for grid in &mut finer.components {
            *grid = bisect(grid);
        }
        let (mut problem, mut replay) = self.reconstruct_refining(&controls, finer, deadline)?;
        let mut error = TimeIntegrationError::between(
            self.case(),
            schedule,
            &replay,
            accuracy,
            self.routing.has_projection,
        )?;
        let mut refinement = TimeRefinement {
            hydraulic_defect: error.normalized_max,
            transport_defect: 0.,
            events: Vec::new(),
            ranges: None,
        };
        if self.routing.has_projection {
            // First compare hydraulic partitions at the original projection.
            // Then compare projections on the finer hydraulic partition. The
            // returned trajectory, not just the error estimate, uses both.
            let mut finer = replay.time.steps();
            finer.transport_substeps = refine_transport(finer.transport_substeps)?;
            let (transport, transported) = self.reconstruct_refining(&controls, finer, deadline)?;
            let defect =
                TimeIntegrationError::between(self.case(), &replay, &transported, accuracy, true)?;
            refinement.transport_defect = defect.normalized_max;
            error.include(defect);
            error.include(TimeIntegrationError::between(
                self.case(),
                schedule,
                &transported,
                accuracy,
                true,
            )?);
            problem = transport;
            replay = transported;
        }
        if self.routing.has_dispersion {
            let coarse = (schedule.time != self.time)
                .then(|| self.on_time(&schedule.time, deadline))
                .transpose()?;
            let excess = problem.storage_path_error(
                &replay,
                accuracy,
                &mut error,
                &mut refinement.events,
                deadline,
            )?;
            replay.validation.include_excess(excess, PHYSICAL);
            coarse.as_ref().unwrap_or(self).storage_path_error(
                schedule,
                accuracy,
                &mut error,
                &mut refinement.events,
                deadline,
            )?;
        }
        problem.fall_error(&replay, accuracy, &mut error, &mut refinement.events);
        if !replay.validation.feasible {
            let ranges = OperatingPoints::operating_ranges(&problem, &replay, deadline)?;
            refinement.ranges = Some(ranges);
        }
        deadline.check()?;
        Ok(Replayed {
            finer: replay,
            time_error: error,
            refinement,
        })
    }
}

/// Number of equal parts for each cell, given its error and the largest
/// error over the tolerance.
///
/// Predict the reduction in the squared local error when a cell is
/// split. For the second-order hydraulic method, n equal substeps
/// reduce a squared error indicator by n^4. Allocate additional cells
/// by the reduction per added cell until the measured error is expected
/// to reach the tolerance. The next replay, not this prediction,
/// decides time convergence.
fn subdivisions(defects: &[Vec<f64>], hydraulic_defect: f64) -> Vec<Vec<usize>> {
    let maximum = defects.iter().flatten().copied().fold(0., f64::max);
    let mut subdivisions: Vec<_> = defects.iter().map(|row| vec![1; row.len()]).collect();
    if maximum == 0. {
        return subdivisions;
    }
    let mut priorities = std::collections::BinaryHeap::new();
    let mut remaining = 0.;
    let weight = |d: f64| {
        if maximum.is_infinite() {
            if d.is_infinite() { 1. } else { 0. }
        } else {
            (d / maximum).powi(2)
        }
    };
    let reduction = |n: usize| (n as f64).powi(-4) - ((n + 1) as f64).powi(-4);
    for (c, row) in defects.iter().enumerate() {
        for (t, &d) in row.iter().enumerate() {
            let w = weight(d);
            if w > 0. {
                remaining += w;
                priorities.push(((w * reduction(1)).to_bits(), c, t));
            }
        }
    }
    // Eight parts reduce an error 64 times at most. A round that asked for
    // more would divide every cell, also those without a notable error.
    // Ask for what four parts give, and let the next replay decide.
    let ratio = hydraulic_defect.clamp(2., 16.);
    let target = remaining / ratio.powi(2);
    while remaining > target {
        let Some((priority, c, t)) = priorities.pop() else {
            break;
        };
        let n = subdivisions[c][t];
        let gain = f64::from_bits(priority);
        remaining -= gain;
        subdivisions[c][t] = n + 1;
        // Diminishing marginal reductions make this greedy allocation
        // optimal for the separable predicted error and integer cell cost.
        // Limit a single adaptation to eight substeps before re-estimating.
        if n + 1 < 8 {
            let next = weight(defects[c][t]) * reduction(n + 1);
            priorities.push((next.to_bits(), c, t));
        }
    }
    subdivisions
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::*;

    #[test]
    fn only_steps_with_a_notable_error_are_divided() {
        // The first hour carries nearly all of the error, a thousand times
        // too much. The others are accurate enough as they are.
        let mut defects = vec![vec![1e-3; 48], vec![1e-3; 48]];
        defects[0][0] = 1000.;
        let parts = subdivisions(&defects, 1000.);
        assert!(parts[0][0] >= 4);
        assert_eq!(parts.iter().flatten().filter(|&&n| n > 1).count(), 1);
        assert_eq!(subdivisions(&[vec![0.; 3]], 5.), [[1; 3]]);
    }

    #[test]
    fn physical_storage_violation_is_not_transport_quadrature_error() {
        let system = HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
                name: "Lake".into(),
                storage: Bounds::new(0., 1000.),
                initial_storage: 900.,
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 0.,
                    curvature: 0.,
                },
                water_value: 0.,
                history: Default::default(),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.0.into(),
            }],
            rivers: vec![River {
                name: "Reach".into(),
                source: "Lake".into(),
                target: "Sea".into(),
                capacity: 10.,
                minimum_flow: 0.,
                switching: Default::default(),
                transport: RiverTransport::Distributed {
                    curves: vec![
                        DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap(),
                        DelayCurve::new(10., vec![0., 0.5], vec![1.]).unwrap(),
                    ],
                },
                allocation: 1.,
                inflow: 0.0.into(),
                water_value: 0.,
                history: Default::default(),
            }],
            ..Default::default()
        };
        let mut case = ScheduleCase::new(system, vec![0., 1.], vec![0.]);
        case.system.reservoirs[0].inflow = 1.0.into();
        let problem = PreparedProblem::new(&case).unwrap();
        let controls = Controls {
            river_withdrawal: vec![vec![0.]],
            ..Default::default()
        };
        let schedule = problem.reconstruct(&controls).unwrap();
        let Replayed {
            finer: fine,
            time_error: error,
            refinement,
        } = problem
            .replay_before(&schedule, &TimeAccuracy::default(), Deadline::default())
            .unwrap();
        // The rising storage is integrated exactly on both time grids;
        // the reservoir is nevertheless overfull, and must not be accepted.
        assert!(!schedule.validation.feasible && !fine.validation.feasible);
        assert!(!error.converged());
        assert!((fine.storage[0].last().unwrap() - 4500.).abs() < 1e-6);
        assert!(refinement.hydraulic_defect < 1e-7);
        assert!(refinement.transport_defect < 1e-7);
    }

    #[test]
    fn exact_stationary_replay_and_invalid_numerical_inputs() {
        let system = HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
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
                history: Default::default(),
            }],
            ..Default::default()
        };
        let case = ScheduleCase::new(system, vec![0., 0.5, 2.], vec![50., 100.]);
        let problem = PreparedProblem::new(&case).unwrap();
        let controls = Controls {
            ..Default::default()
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
            Err(Error::TimeLimit)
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
