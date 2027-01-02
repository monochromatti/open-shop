//! A search for the best schedule: what a caller may choose, and what comes of
//! it.

use super::{
    outcome::{FailedSearch, SearchEvent, Solution, SolveError},
    solve::{Found, Trace},
};
use crate::{
    BoundScope, Controls, Error, ObjectiveBound, PreparedProblem, Schedule, ScheduleCase,
    ScheduleTime, SolveOptions, VerifiedSchedule,
    optimization::bound::{Candidate, Goal, Search, Value},
};
use std::{convert::Infallible, time::Instant};

/// What a search starts from: the decisions of an earlier schedule.
///
/// [`Controls`] and a [`Schedule`] of the same case convert to a start.
/// [`Problem::start_for`](crate::Problem::start_for) makes one for another case.
#[derive(Clone, Debug)]
pub struct Start {
    pub(super) controls: Controls,
    /// The operating grid of a schedule and its time steps. Controls alone are
    /// reconstructed on the steps of the case.
    pub(super) times: Option<(Vec<f64>, ScheduleTime)>,
}

impl From<Controls> for Start {
    fn from(controls: Controls) -> Self {
        let times = None;
        Self { controls, times }
    }
}

impl TryFrom<&Schedule> for Start {
    type Error = Error;
    fn try_from(schedule: &Schedule) -> Result<Self, Error> {
        Ok(Self {
            controls: schedule.controls()?,
            times: Some((schedule.operating_grid.clone(), schedule.time.clone())),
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
    /// The decisions of a schedule of `problem` for another case, whose times
    /// are `t_to = t_from + shift`.
    pub(super) fn for_case(
        schedule: &Schedule,
        problem: &PreparedProblem<'_>,
        to: &ScheduleCase,
        shift: f64,
    ) -> Result<Self, Error> {
        let from = problem.case();
        problem.check_objects(schedule)?;
        let mut earlier = schedule.controls()?;
        earlier.validate_shape(problem)?;
        let mut controls = earlier.for_case(from, to, shift)?;
        if shift != 0. || !same_objects(from, to) || !from.grid.ends_with(&to.grid) {
            return Ok(controls.into());
        }
        // The case is what remains of the earlier one.
        let (edge, time) = (from.grid.len() - to.grid.len(), to.grid[0]);
        if let Some(capacity) = &mut earlier.reserve_capacity {
            for row in capacity.up.iter_mut().chain(&mut capacity.down).flatten() {
                row.drain(..edge);
            }
        }
        if let Some(guess) = &mut earlier.head_guess {
            let first = guess.grid.partition_point(|&t| t < time);
            guess.grid.drain(..first);
            for row in &mut guess.head {
                row.drain(..first);
            }
        }
        controls.reserve_capacity = earlier.reserve_capacity;
        controls.head_guess = earlier.head_guess;
        let same_steps = edge > 0 || from.transport_substeps == to.transport_substeps;
        let times = same_steps.then(|| {
            let mut steps = schedule.time.clone();
            steps.advance(time);
            (to.grid.clone(), steps)
        });
        Ok(Self { controls, times })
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

/// A search that has not begun. [`Problem::search`](crate::Problem::search)
/// makes one and [`run`](Self::run) carries it out.
#[must_use = "a search does nothing until `run`"]
pub struct SearchBuilder<'p> {
    problem: &'p PreparedProblem<'p>,
    options: &'p SolveOptions,
    start: Option<Result<Start, Error>>,
    progress: Option<Progress<'p>>,
    until: Option<Instant>,
    incumbent: Option<Incumbent<'p>>,
}

pub(super) type Progress<'p> = Box<dyn FnMut(&SearchEvent) + Send + 'p>;
pub(super) type Incumbent<'p> = Box<dyn FnMut(&Schedule, &super::SearchLog) + Send + 'p>;

impl<'p> SearchBuilder<'p> {
    pub(super) fn new(problem: &'p PreparedProblem<'p>, options: &'p SolveOptions) -> Self {
        Self {
            problem,
            options,
            start: None,
            progress: None,
            until: None,
            incumbent: None,
        }
    }

    /// Begin from the decisions of a schedule of this case, from [`Controls`],
    /// or from the [`Start`] that another case gave.
    ///
    /// They are adapted to the unit states and gate positions that the case
    /// allows, reconstructed with its inputs, and repaired by dispatch if they
    /// break limits. Every decision remains free where the case permits, and a
    /// better schedule replaces them. [`run`](Self::run) returns an input error
    /// if the start has other objects or times than the case.
    pub fn start<S>(mut self, start: S) -> Self
    where
        S: TryInto<Start>,
        S::Error: Into<Error>,
    {
        self.start = Some(start.try_into().map_err(Into::into));
        self
    }

    /// Call `progress` with each step as it finishes, also in a search that
    /// fails. The search waits for it, and may call it from another thread.
    pub fn progress(mut self, progress: impl FnMut(&SearchEvent) + Send + 'p) -> Self {
        self.progress = Some(Box::new(progress));
        self
    }

    /// Limit this search to an absolute deadline, even if preparation has
    /// already used some of the allowance in the options.
    pub fn until(mut self, deadline: Instant) -> Self {
        self.until = Some(deadline);
        self
    }

    /// Copy a strictly improving, independently verified schedule before search
    /// continues. The callback runs on a search thread and should return quickly.
    pub fn incumbent(
        mut self,
        incumbent: impl FnMut(&Schedule, &super::SearchLog) + Send + 'p,
    ) -> Self {
        self.incumbent = Some(Box::new(incumbent));
        self
    }

    /// Search until the gap to the upper bound is small enough or the time is
    /// up. A schedule outside the requested gap is returned too, so check
    /// [`Solution::bound`].
    pub fn run(self) -> Result<Solution, SolveError> {
        let Self {
            problem,
            options,
            start,
            progress,
            until,
            incumbent,
        } = self;
        options.validate()?;
        let start = start.transpose()?;
        if let Some(Start { controls, times }) = &start {
            if times
                .as_ref()
                .is_some_and(|(grid, _)| *grid != problem.case().grid)
            {
                return Err(SolveError::Input(
                    "the start has other operating times than the case: get one from \
                     `start_for` of its own problem"
                        .into(),
                ));
            }
            controls.validate_shape(problem)?;
        } else if options.scope == BoundScope::ScheduleUnitCommitment {
            return Err(SolveError::Input(
                "ScheduleUnitCommitment requires a starting schedule or controls".into(),
            ));
        }
        let mut trace = Trace::new(options.time_limit, until, progress, incumbent);
        let found = problem.find_and_bound(start.as_ref(), options, &mut trace);
        trace.log.elapsed = trace.started.elapsed();
        problem.conclude_search(found, options.scope, trace)
    }
}

impl PreparedProblem<'_> {
    fn find_and_bound(
        &self,
        start: Option<&Start>,
        options: &SolveOptions,
        trace: &mut Trace<'_>,
    ) -> Result<Found, Error> {
        let goal = Goal::of(options);
        let mut found = self.search_schedule(options, start, goal, trace)?;
        // When a gap is requested, linear programs can overestimate generation.
        // With a verified schedule, continue with the spatial model. A failure
        // here keeps the bound from the first pass.
        if goal.tighten
            && options.scope == BoundScope::Case
            && let (Some(schedule), Ok(relaxation)) = (&found.schedule, &found.relaxation)
            && let (compared, upper) = (self.compared(schedule), relaxation.upper_bound)
            && !goal.reached(upper, compared.on_case)
            && trace.deadline.remaining() > 0.01
        {
            let search = Search::Tighten(compared, upper);
            let none = |_: &Candidate| Value::default();
            if let Ok(tighter) = self.solve_relaxation(search, trace.deadline, goal, &none)
                && tighter.upper_bound < relaxation.upper_bound
            {
                found.relaxation = Ok(tighter);
            }
        }
        Ok(found)
    }

    /// A verified schedule is a solution, whatever became of the bound. Without
    /// one, the relaxation tells whether none exists.
    pub(super) fn conclude_search(
        &self,
        found: Result<Found, Error>,
        scope: BoundScope,
        trace: Trace<'_>,
    ) -> Result<Solution, SolveError> {
        let Found {
            schedule,
            relaxation,
        } = found.unwrap_or_else(|error| Found {
            schedule: None,
            relaxation: Err(error),
        });
        if let Some(schedule) = schedule {
            let bound = relaxation
                .and_then(|r| ObjectiveBound::new(self, self.compared(&schedule), scope, &r));
            return Ok(Solution {
                schedule,
                bound: bound.map_err(|error| error.to_string()),
                log: trace.log,
            });
        }
        let (error, upper_bound) = match relaxation {
            Ok(relaxation) => {
                let error = Error::NoSolution("no plan passed verification".into());
                (error, Some(relaxation.upper_bound.income()))
            }
            Err(error) => (error, None),
        };
        let search = FailedSearch {
            out_of_time: matches!(error, Error::TimeLimit) || trace.deadline.remaining() <= 0.01,
            nearest: trace.nearest.map(|schedule| self.unverified(schedule)),
            upper_bound,
            log: trace.log,
        };
        Err(SolveError::new(error, search))
    }
}
