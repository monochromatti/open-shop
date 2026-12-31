//! An upper bound on the income of every schedule.
//!
//! The bound holds for the time steps of the case. A schedule keeps the steps
//! that each of its hydraulic systems needs, which can be finer. Its income
//! then differs from that of the same controls on the case's steps by the
//! error of these. See [`ObjectiveBound::value_on_case_steps`].

use crate::{
    BoundScope, Error, ObjectiveBound, PreparedProblem, Schedule, deadline::Deadline,
    optimization::bound::Search,
};
use std::time::{Duration, Instant};

impl PreparedProblem<'_> {
    /// Bound the objective on the time steps of the case, and compare the
    /// supplied schedule, reconstructed on its own steps. The bound does not
    /// concern the continuous-time problem. The allowance in seconds covers the
    /// linear and spatial solves.
    pub fn objective_bound(
        &self,
        schedule: &Schedule,
        scope: BoundScope,
        time_limit: f64,
    ) -> Result<ObjectiveBound, Error> {
        let allowance = Duration::try_from_secs_f64(time_limit)
            .ok()
            .filter(|time| !time.is_zero())
            .ok_or_else(|| {
                Error::Input("objective bound needs a positive finite allowance".into())
            })?;
        let schedule = self.feasible_start(schedule)?;
        let deadline = Deadline::after(Instant::now(), allowance.as_secs_f64());
        let relaxation = self.solve_relaxation(
            Search::Bound(&schedule, scope),
            deadline,
            0.,
            &|_| None,
            None,
        )?;
        ObjectiveBound::new(self, &schedule, scope, &relaxation)
    }

    /// A supplied schedule reconstructed on its own steps with the inputs of
    /// this case.
    fn feasible_start(&self, schedule: &Schedule) -> Result<Schedule, Error> {
        if schedule.operating_grid != self.case().grid {
            return Err(Error::Input(
                "schedule operating grid does not match the case".into(),
            ));
        }
        self.warm_start(
            &schedule.controls()?,
            Some(&schedule.time),
            Deadline::default(),
        )
        .ok()
        .filter(|s| s.validation.feasible && s.objective.is_finite())
        .ok_or_else(|| Error::Input("objective bounds require a feasible schedule".into()))
    }
}
