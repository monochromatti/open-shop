//! Updating, advancing and persisting a prepared scheduling problem.

use crate::{Controls, Error, Schedule, ScheduleCase, SchedulingProblem, TimeAccuracy};
use serde::{Deserialize, Deserializer, Serialize, Serializer, de};

const STATE_VERSION: u32 = 3;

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
    pub(crate) time: crate::ScheduleTime,
    pub(crate) transport_substeps: usize,
    verified_with: Option<TimeAccuracy>,
}

impl Plan {
    fn verified(schedule: &Schedule, controls: Controls, accuracy: &TimeAccuracy) -> Self {
        Self {
            controls,
            time: schedule.time.clone(),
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
        self.time.advance(time);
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
    /// Compatible saved controls initialize the next solve. A rejected update
    /// leaves the inputs and verified schedule available.
    pub fn update(&mut self, edit: impl FnOnce(&mut ScheduleCase)) -> Result<(), Error> {
        let mut case = self.case().clone();
        edit(&mut case);
        let retain_start = self.plan.is_some() && same_control_axes(self.case(), &case);
        let mut next = Self::from_owned(case)?;
        if retain_start && let Some(mut start) = self.plan.take() {
            start.verified_with = None;
            if self.problem.layout.components.node != next.problem.layout.components.node {
                start.time = next
                    .problem
                    .layout
                    .schedule_time(&next.problem.data.topology);
            }
            next.plan = Some(start);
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
        let case = self.problem.carry_out(schedule, time)?;
        let edge = self.case().grid.len() - case.grid.len();
        let mut next = Self::from_owned(case)?;
        if let Some(mut start) = self.plan.take() {
            start.advance(edge, time);
            next.plan = Some(start);
        }
        *self = next;
        Ok(())
    }

    /// Start the next solve from these controls. If they cannot be simulated
    /// with the current inputs, the search begins without them.
    pub fn start_from(&mut self, controls: Controls) {
        let problem = &self.problem;
        self.schedule = None;
        self.plan = Some(Plan {
            controls,
            time: problem.layout.schedule_time(&problem.data.topology),
            transport_substeps: problem.routing.transport_substeps,
            verified_with: None,
        });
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
        let Some(accuracy) = &plan.verified_with else {
            return Ok(None);
        };
        let mut physical = self
            .problem
            .on_time_before(
                &plan.time,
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
