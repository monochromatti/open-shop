//! Updating, advancing and persisting a prepared scheduling problem, and
//! continuing a horizon from independently reconstructed history.

use crate::numerics::accuracy::PHYSICAL;
use crate::numerics::time_grid::map_rows;
use crate::operation::limits::{Limit, Measure, Quantity, Window};
use crate::{
    Controls, Error, History, PreparedProblem, Schedule, ScheduleCase, ScheduleTime,
    SchedulingProblem, TimeAccuracy, VerifiedSchedule,
};
use serde::{Deserialize, Deserializer, Serialize, Serializer, de};

const STATE_VERSION: u32 = 5;

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct State<C> {
    version: u32,
    case: C,
    start: Option<SavedPlan>,
}

/// What the next solve starts from.
#[derive(Clone, Debug)]
pub(crate) enum Plan {
    /// Controls that current inputs may invalidate. Without `time`, they are
    /// reconstructed on the steps of the case.
    Controls {
        controls: Controls,
        time: Option<ScheduleTime>,
    },
    /// Controls that reproduce a verified schedule of the current inputs.
    Verified {
        controls: Controls,
        schedule: Box<VerifiedSchedule>,
        accuracy: TimeAccuracy,
    },
}

/// A plan as it is stored. A schedule is verified again when it is loaded.
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields, rename_all = "snake_case")]
enum SavedPlan {
    Controls {
        controls: Controls,
        time: Option<ScheduleTime>,
    },
    Verified {
        controls: Controls,
        time: ScheduleTime,
        accuracy: TimeAccuracy,
    },
}

impl Plan {
    pub(crate) fn controls(&self) -> &Controls {
        match self {
            Plan::Controls { controls, .. } | Plan::Verified { controls, .. } => controls,
        }
    }

    pub(crate) fn time(&self) -> Option<&ScheduleTime> {
        match self {
            Plan::Controls { time, .. } => time.as_ref(),
            Plan::Verified { schedule, .. } => Some(&schedule.time),
        }
    }

    /// The controls that remain after `edge` operating intervals, at `time`.
    fn after(&self, edge: usize, time: f64) -> Self {
        let mut controls = self.controls().clone();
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
        let mut partitions = self.time().cloned();
        if let Some(partitions) = &mut partitions {
            partitions.advance(time);
        }
        Plan::Controls {
            controls,
            time: partitions,
        }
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
    pub fn schedule(&self) -> Option<&VerifiedSchedule> {
        match &self.plan {
            Some(Plan::Verified { schedule, .. }) => Some(schedule.as_ref()),
            _ => None,
        }
    }

    /// Edit the input data and prepare the updated problem.
    ///
    /// Saved controls initialize the next solve, mapped across time-window or
    /// grid changes when the same watercourse components remain. A rejected
    /// update leaves the inputs and verified schedule available.
    pub fn update(&mut self, edit: impl FnOnce(&mut ScheduleCase)) -> Result<(), Error> {
        let mut case = self.case().clone();
        edit(&mut case);
        let mut next = Self::from_owned(case)?;
        if let Some(plan) = &self.plan {
            let (old, new) = (&self.problem, &next.problem);
            next.plan = if same_control_axes(old.case(), new.case()) {
                let same_components = old.layout.components.node == new.layout.components.node;
                let time = |time| if same_components { time } else { &new.time };
                Some(Plan::Controls {
                    controls: plan.controls().clone(),
                    time: plan.time().map(time).cloned(),
                })
            } else {
                let mapped = plan.controls().for_case(old.case(), new.case(), 0.);
                let time = None;
                (mapped.ok()).map(|controls| Plan::Controls { controls, time })
            };
        }
        *self = next;
        Ok(())
    }

    /// Carry forward the current verified schedule through an interior
    /// operating boundary, expressed in absolute hours. The elapsed controls
    /// become physical and operating history, and the remaining controls
    /// initialize the next solve.
    pub fn advance(&mut self, time: f64) -> Result<(), Error> {
        let Some(plan @ Plan::Verified { schedule, .. }) = &self.plan else {
            return Err(Error::Input(
                "advancing requires a verified schedule".into(),
            ));
        };
        let case = self.problem.restart_case(schedule, time)?;
        let edge = self.case().grid.len() - case.grid.len();
        let mut next = Self::from_owned(case)?;
        next.plan = Some(plan.after(edge, time));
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
        let time = None;
        self.plan = Some(Plan::Controls { controls, time });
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
        self.plan = Some(self.verified_plan(controls, &schedule.time, accuracy.clone())?);
        Ok(())
    }

    fn verified_plan(
        &self,
        controls: Controls,
        time: &ScheduleTime,
        accuracy: TimeAccuracy,
    ) -> Result<Plan, Error> {
        let deadline = crate::deadline::Deadline::default();
        let physical = (self.problem.on_time(time, deadline)?).reconstruct(&controls)?;
        let schedule = VerifiedSchedule::new(self.verify(physical, &accuracy)?)
            .ok_or_else(|| Error::Input("saved schedule failed physical verification".into()))?;
        Ok(Plan::Verified {
            controls,
            schedule: Box::new(schedule),
            accuracy,
        })
    }
}

impl Serialize for SchedulingProblem<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let start = self.plan.clone().map(|plan| match plan {
            Plan::Controls { controls, time } => SavedPlan::Controls { controls, time },
            Plan::Verified {
                controls,
                schedule,
                accuracy,
            } => SavedPlan::Verified {
                controls,
                time: schedule.time.clone(),
                accuracy,
            },
        });
        State {
            version: STATE_VERSION,
            case: self.case(),
            start,
        }
        .serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for SchedulingProblem<'_> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let state = State::<ScheduleCase>::deserialize(deserializer)?;
        if state.version != STATE_VERSION {
            return Err(de::Error::custom(format!(
                "unsupported scheduling state version {}",
                state.version
            )));
        }
        let mut problem = Self::from_owned(state.case).map_err(de::Error::custom)?;
        problem.plan = match state.start {
            None => None,
            Some(SavedPlan::Controls { controls, time }) => Some(Plan::Controls { controls, time }),
            Some(SavedPlan::Verified {
                controls,
                time,
                accuracy,
            }) => {
                let plan = problem.verified_plan(controls, &time, accuracy);
                Some(plan.map_err(de::Error::custom)?)
            }
        };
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
        let deadline = crate::deadline::Deadline::default();
        let problem = self.on_time(&schedule.time, deadline)?;
        let controls = problem.held_controls(schedule, &problem.mesh)?;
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
