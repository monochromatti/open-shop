//! Starting a search from an earlier schedule, and continuing a horizon from
//! independently reconstructed history.

use crate::numerics::accuracy::PHYSICAL;
use crate::numerics::time_grid::map_rows;
use crate::operation::breaches::Breaches;
use crate::operation::limits::{Limit, Measure, Quantity, Window};
use crate::{
    Controls, Error, History, PreparedProblem, Schedule, ScheduleCase, ScheduleTime,
    VerifiedSchedule,
};
use serde::{Deserialize, Serialize};
use std::convert::Infallible;

/// What a search starts from: the controls of an earlier schedule, and the time
/// steps on which they were found if these are known.
///
/// A [`Schedule`] of the same case converts to its start. For another case, move
/// it with [`for_case`](Self::for_case).
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Start {
    pub controls: Controls,
    /// Without it, the controls are reconstructed on the steps of the case.
    #[serde(default)]
    pub time: Option<ScheduleTime>,
}

impl From<Controls> for Start {
    fn from(controls: Controls) -> Self {
        let time = None;
        Self { controls, time }
    }
}

impl TryFrom<&Schedule> for Start {
    type Error = Error;
    fn try_from(schedule: &Schedule) -> Result<Self, Error> {
        Ok(Self {
            controls: schedule.controls()?,
            time: Some(schedule.time.clone()),
        })
    }
}

impl TryFrom<&VerifiedSchedule> for Start {
    type Error = Error;
    fn try_from(schedule: &VerifiedSchedule) -> Result<Self, Error> {
        Self::try_from(&**schedule)
    }
}

impl From<Infallible> for Error {
    fn from(never: Infallible) -> Self {
        match never {}
    }
}

impl Start {
    /// The same decisions for another case, with times mapped by
    /// `t_to = t_from + shift` hours (`shift = origin_from - origin_to`).
    ///
    /// If the other case has the same objects and the last operating intervals
    /// of `from`, or all of them, the start keeps the time steps, reserve offers
    /// and guess of the heads for these. Otherwise the decisions are mapped as
    /// by [`Controls::for_case`].
    pub fn for_case(
        &self,
        from: &ScheduleCase,
        to: &ScheduleCase,
        shift: f64,
    ) -> Result<Self, Error> {
        let continued = shift == 0. && same_objects(from, to) && from.grid.ends_with(&to.grid);
        // Checks the shape too.
        let mapped = self.controls.for_case(from, to, shift)?;
        if !continued {
            return Ok(mapped.into());
        }
        let mut start = self.clone();
        start.drop_before(from.grid.len() - to.grid.len(), to.grid[0]);
        if from.grid.len() == to.grid.len() && from.transport_substeps != to.transport_substeps {
            start.time = None;
        }
        Ok(start)
    }

    /// Leave out the first `edge` operating intervals, which end at `time`.
    fn drop_before(&mut self, edge: usize, time: f64) {
        let controls = &mut self.controls;
        for row in &mut controls.commitment {
            row.drain(..edge);
        }
        for row in (controls.unit_flow.iter_mut())
            .chain(&mut controls.river_withdrawal)
            .chain(&mut controls.tunnel_opening)
        {
            row.drain(..edge);
        }
        if let Some(capacity) = &mut controls.reserve_capacity {
            for row in capacity.up.iter_mut().chain(&mut capacity.down).flatten() {
                row.drain(..edge);
            }
        }
        if let Some(guess) = &mut controls.head_guess {
            let first = guess.grid.partition_point(|&t| t < time);
            guess.grid.drain(..first);
            for row in &mut guess.head {
                row.drain(..first);
            }
        }
        if let Some(steps) = &mut self.time {
            steps.advance(time);
        }
    }

    pub(super) fn parts(&self) -> (&Controls, Option<&ScheduleTime>) {
        (&self.controls, self.time.as_ref())
    }
}

/// Whether every array of controls has the same rows in both cases.
fn same_objects(a: &ScheduleCase, b: &ScheduleCase) -> bool {
    let (x, y) = (&a.system, &b.system);
    macro_rules! same_names {
        ($($objects:ident),*) => {
            $(x.$objects.iter().map(|v| &v.name).eq(y.$objects.iter().map(|v| &v.name)))&&*
        };
    }
    same_names!(units, tunnels, rivers, reservoirs, boundaries)
        && x.junctions() == y.junctions()
        && (a.reserve_groups.iter().map(|v| (&v.name, &v.units)))
            .eq(b.reserve_groups.iter().map(|v| (&v.name, &v.units)))
}

impl PreparedProblem<'_> {
    /// Continue from an operating boundary after the start, using the supplied
    /// controls on their hydraulic grid and at their transport resolution. The
    /// executed prefix becomes storage, release, flow, unit and gate history.
    /// Times remain absolute.
    ///
    /// The source controls must reconstruct a feasible schedule. A period that
    /// began before the restart keeps its limits and prices, and the executed
    /// part counts through the histories. Periods that have ended are dropped.
    /// The new objective measures changes in water value from the restart state.
    /// At the end of the horizon nothing remains to be planned: the grid has a
    /// single time, and another horizon can follow.
    pub fn restart_case(&self, schedule: &Schedule, time: f64) -> Result<ScheduleCase, Error> {
        let original = self.case();
        let edge = original
            .grid
            .iter()
            .position(|&x| x == time)
            .filter(|&i| i > 0)
            .ok_or_else(|| {
                Error::Input("restart time must be an operating boundary after the start".into())
            })?;
        if schedule.operating_grid != original.grid {
            return Err(Error::Input(
                "restart schedule has a different operating grid".into(),
            ));
        }
        let deadline = crate::deadline::Deadline::default();
        let problem = self.on_time(&schedule.time, deadline)?;
        let controls = problem.held_controls(schedule)?;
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
        next.transport_substeps = physical.time.transport_substeps();

        // Exact history needs the routed release series, rather than hydraulic
        // cell averages, because a delayed inflow can change inside a cell.
        let columns = problem.routing.physical_columns(&physical);
        let storage_paths = if problem.routing.has_dispersion
            || next.system.reservoirs.iter().any(|r| {
                !r.history.is_empty() || next.limits.iter().any(|l| crosses(l, &r.name, time))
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
            && problem.storage_path_residual(paths, &mut Vec::new(), &mut Breaches::ignored())
                > PHYSICAL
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
            let crossed = next
                .limits
                .iter()
                .any(|l| crosses(l, &reservoir.name, time));
            let history = &mut reservoir.history;
            if crossed || !history.is_empty() {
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

        let unit_flow = map_rows(&physical.unit_flow, |g, row| {
            problem.layout.unit_flow(g).mean_row(row, 0.)
        })?;
        let unit_power = map_rows(&physical.unit_power, |g, row| {
            problem
                .layout
                .plant(problem.data.topology.unit_plants[g])
                .mean_row(row, 0.)
        })?;
        for (g, unit) in next.system.units.iter_mut().enumerate() {
            let history = &mut unit.history;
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
            if let Some(gate) = &mut tunnel.gate {
                for (w, &opening) in executed().zip(&controls.tunnel_opening[e]) {
                    gate.history.hold(w[0], w[1], opening);
                }
            }
        }
        for (r, river) in next.system.rivers.iter_mut().enumerate() {
            problem
                .routing
                .record_release_history(r, time, &columns, river)?;
        }

        for (limit, recorded) in next.limits.iter_mut().zip(&problem.limits.recorded) {
            for piece in recorded.iter().flatten() {
                let [from, to] = piece.window;
                if to <= time {
                    limit.history.hold(from, to, piece.mean.value(&columns));
                }
            }
        }
        next.limits.retain_mut(|limit| match &mut limit.window {
            Some(Window::At(assessed)) => *assessed > time,
            Some(Window::Periods(times)) => {
                // A change compares a period with the one before it.
                let earlier = usize::from(
                    limit.measure == Measure::Change
                        && matches!(limit.quantity, Quantity::Flow { .. } | Quantity::Power(_)),
                );
                let ended = times[1..].iter().take_while(|t| **t <= time).count();
                times.drain(..ended.saturating_sub(earlier).min(times.len() - 1));
                times.last().is_some_and(|end| *end > time)
            }
            _ => true,
        });
        Ok(next)
    }
}

/// Whether the limit observes the range of this level across `time`.
fn crosses(limit: &Limit, reservoir: &str, time: f64) -> bool {
    limit.measure == Measure::Range
        && matches!(&limit.quantity, Quantity::Level(name) if name == reservoir)
        && matches!(&limit.window, Some(Window::Periods(times))
            if times.windows(2).any(|w| w[0] < time && time < w[1]))
}
