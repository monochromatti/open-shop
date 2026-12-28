//! Updating, advancing and persisting a prepared scheduling problem, and
//! continuing a horizon from independently reconstructed history.

use crate::numerics::accuracy::PHYSICAL;
use crate::numerics::time_grid::map_rows;
use crate::operation::limits::{Limit, Measure, Quantity, Window};
use crate::{
    Controls, Error, History, PreparedProblem, Schedule, ScheduleCase, SchedulingProblem,
    TimeAccuracy,
};
use serde::{Deserialize, Deserializer, Serialize, Serializer, de};

const STATE_VERSION: u32 = 4;

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct State<C, P> {
    version: u32,
    case: C,
    start: Option<P>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Plan {
    pub(crate) controls: Controls,
    /// Time partitions of the controls. Absent for controls supplied by the
    /// caller, which are reconstructed on the steps of the case.
    pub(crate) time: Option<crate::ScheduleTime>,
    pub(crate) transport_substeps: usize,
    verified_with: Option<TimeAccuracy>,
}

impl Plan {
    fn verified(schedule: &Schedule, controls: Controls, accuracy: &TimeAccuracy) -> Self {
        Self {
            controls,
            time: Some(schedule.time.clone()),
            transport_substeps: schedule.transport_substeps,
            verified_with: Some(accuracy.clone()),
        }
    }

    fn advance(&mut self, edge: usize, time: f64) {
        let controls = &mut self.controls;
        for row in &mut controls.commitment {
            row.drain(..edge);
        }
        for row in controls
            .unit_flow
            .iter_mut()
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
        if let Some(partitions) = &mut self.time {
            partitions.advance(time);
        }
        self.verified_with = None;
    }
}

fn same_control_axes(a: &ScheduleCase, b: &ScheduleCase) -> bool {
    let (x, y) = (&a.system, &b.system);
    a.grid == b.grid
        && a.transport_substeps == b.transport_substeps
        && x.units
            .iter()
            .map(|v| &v.name)
            .eq(y.units.iter().map(|v| &v.name))
        && x.tunnels
            .iter()
            .map(|v| &v.name)
            .eq(y.tunnels.iter().map(|v| &v.name))
        && x.rivers
            .iter()
            .map(|v| &v.name)
            .eq(y.rivers.iter().map(|v| &v.name))
        && x.reservoirs
            .iter()
            .map(|v| &v.name)
            .eq(y.reservoirs.iter().map(|v| &v.name))
        && x.junctions() == y.junctions()
        && x.boundaries
            .iter()
            .map(|v| &v.name)
            .eq(y.boundaries.iter().map(|v| &v.name))
        && a.reserve_groups
            .iter()
            .map(|v| (&v.name, &v.units))
            .eq(b.reserve_groups.iter().map(|v| (&v.name, &v.units)))
}

impl SchedulingProblem<'_> {
    /// The latest verified schedule for the current inputs, if one is available.
    pub fn schedule(&self) -> Option<&Schedule> {
        self.schedule.as_ref()
    }

    /// Edit the input data and prepare the updated problem.
    ///
    /// Saved controls initialize the next solve, mapped across time-window or
    /// grid changes when the same watercourse components remain. A rejected
    /// update leaves the inputs and verified schedule available.
    pub fn update(&mut self, edit: impl FnOnce(&mut ScheduleCase)) -> Result<(), Error> {
        let mut case = self.case().clone();
        edit(&mut case);
        let retain_start = self.plan.is_some() && same_control_axes(self.case(), &case);
        let mut next = Self::from_owned(case)?;
        if let Some(mut start) = self.plan.take() {
            if retain_start {
                start.verified_with = None;
                if self.problem.layout.components.node != next.problem.layout.components.node
                    && start.time.is_some()
                {
                    let problem = &next.problem;
                    start.time = Some(problem.layout.schedule_time(&problem.data.topology));
                }
                next.plan = Some(start);
            } else if let Ok(controls) = start.controls.for_case(self.case(), next.case(), 0.) {
                next.plan = Some(Plan {
                    controls,
                    time: None,
                    transport_substeps: next.problem.routing.transport_substeps,
                    verified_with: None,
                });
            }
        }
        *self = next;
        Ok(())
    }

    /// Carry forward the current verified schedule through an interior
    /// operating boundary, expressed in absolute hours. The elapsed controls
    /// become physical and operating history, and the remaining controls
    /// initialize the next solve.
    pub fn advance(&mut self, time: f64) -> Result<(), Error> {
        let Some(schedule) = &self.schedule else {
            return Err(Error::Input(
                "advancing requires a verified schedule".into(),
            ));
        };
        let case = self.problem.restart_case(schedule, time)?;
        let edge = self.case().grid.len() - case.grid.len();
        let mut next = Self::from_owned(case)?;
        if let Some(mut start) = self.plan.take() {
            start.advance(edge, time);
            next.plan = Some(start);
        }
        *self = next;
        Ok(())
    }

    /// Start the next solve from physical controls on this case's grid. They
    /// are adapted to the case's allowed unit states and gate positions,
    /// reconstructed with the current inputs (on finer steps where a hydraulic
    /// step fails), and repaired by dispatch if limits are violated. Controls
    /// of another shape than the case are an error. Unit states and gate
    /// positions remain free wherever the case permits, and a better schedule
    /// replaces them.
    pub fn start_from(&mut self, controls: Controls) -> Result<(), Error> {
        controls.validate_shape(&self.problem)?;
        self.schedule = None;
        self.plan = Some(Plan {
            controls,
            time: None,
            transport_substeps: self.problem.routing.transport_substeps,
            verified_with: None,
        });
        Ok(())
    }

    /// Import a plan by independently reconstructing and replaying its controls.
    pub fn set_schedule(
        &mut self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
    ) -> Result<(), Error> {
        let mesh =
            crate::numerics::time_grid::TimeDiscretization::new(&self.case().grid, &schedule.grid)?;
        let controls = self.problem.held_controls(schedule, &mesh)?;
        let plan = Plan::verified(schedule, controls, accuracy);
        self.schedule = self.restore_schedule(&plan)?;
        self.plan = Some(plan);
        Ok(())
    }

    pub(crate) fn remember(
        &mut self,
        schedule: &Schedule,
        accuracy: &TimeAccuracy,
    ) -> Result<(), Error> {
        if schedule.validation.feasible
            && schedule.time_error.as_ref().is_some_and(|e| e.converged())
        {
            self.plan = Some(Plan::verified(schedule, schedule.controls()?, accuracy));
            self.schedule = Some(schedule.clone());
        }
        Ok(())
    }

    fn restore_schedule(&self, plan: &Plan) -> Result<Option<Schedule>, Error> {
        let (Some(accuracy), Some(time)) = (&plan.verified_with, &plan.time) else {
            return Ok(None);
        };
        let mut physical = self
            .problem
            .on_time_before(
                time,
                plan.transport_substeps,
                crate::deadline::Deadline::default(),
            )?
            .reconstruct_before(&plan.controls, crate::deadline::Deadline::default())?;
        let (fine, error) = self.validate_replay(&physical, accuracy)?;
        if !physical.validation.feasible || !fine.validation.feasible || !error.converged() {
            return Err(Error::Input(
                "saved schedule failed physical verification".into(),
            ));
        }
        physical.time_error = Some(error);
        Ok(Some(physical))
    }
}

impl Serialize for SchedulingProblem<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        State {
            version: STATE_VERSION,
            case: self.case(),
            start: self.plan.as_ref(),
        }
        .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for SchedulingProblem<'_> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let state = State::<ScheduleCase, Plan>::deserialize(deserializer)?;
        if state.version != STATE_VERSION {
            return Err(de::Error::custom(format!(
                "unsupported scheduling state version {}",
                state.version
            )));
        }
        let mut problem = Self::from_owned(state.case).map_err(de::Error::custom)?;
        if let Some(plan) = state.start {
            problem.schedule = problem.restore_schedule(&plan).map_err(de::Error::custom)?;
            problem.plan = Some(plan);
        }
        Ok(problem)
    }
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
        next.transport_substeps = physical.transport_substeps;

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
