//! What a search returns: a schedule that can be carried out, or why there is
//! none. Both carry the log of the search.

use super::violations::{Violation, hour};
use crate::{
    Error, ObjectiveBound, PreparedProblem, Schedule, SolverStatus, VerifiedSchedule,
    numerics::accuracy::HEAD,
};
use std::{fmt, time::Duration};

/// A verified schedule and what is known of how good it is.
#[derive(Clone, Debug)]
pub struct Solution {
    pub schedule: VerifiedSchedule,
    /// Comparison with an upper bound on the income of every schedule on the
    /// time steps of the case, or why there is none.
    pub bound: Result<ObjectiveBound, String>,
    pub log: SearchLog,
}

/// The steps of a search. Times start after case preparation.
#[derive(Clone, Debug, Default)]
pub struct SearchLog {
    /// Steps in the order they finished.
    pub events: Vec<SearchEvent>,
    pub elapsed: Duration,
}

impl SearchLog {
    /// When a schedule was first verified.
    pub fn first_verified(&self) -> Option<Duration> {
        let mut events = self.events.iter();
        let verified = |e: &&SearchEvent| e.result.as_ref().is_ok_and(|trial| trial.verified);
        events.find(verified).map(|event| event.elapsed)
    }
}

/// One finished step of a search.
#[derive(Clone, Debug)]
pub struct SearchEvent {
    /// Wall time from the start of the search to the end of this step.
    pub elapsed: Duration,
    pub step: SearchStep,
    /// The schedule that the step found, or why it found none.
    pub result: Result<Trial, String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SearchStep {
    /// The starting controls reconstructed with the inputs of the case.
    WarmStart,
    /// Nonlinear dispatch of one plan of the search.
    Dispatch,
    /// Final dispatch from the result's own controls.
    Refinement,
}

/// One line, such as `1.24 s, dispatch: 5120.50, verified`.
impl fmt::Display for SearchEvent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let step = match self.step {
            SearchStep::WarmStart => "warm start",
            SearchStep::Dispatch => "dispatch",
            SearchStep::Refinement => "refinement",
        };
        write!(f, "{:.2} s, {step}: ", self.elapsed.as_secs_f64())?;
        match &self.result {
            Err(message) => write!(f, "failed: {message}"),
            Ok(Trial {
                objective,
                verified: true,
                ..
            }) => write!(f, "{objective:.2}, verified"),
            Ok(Trial {
                objective,
                replayed,
                worst,
                ..
            }) => match worst {
                Some(worst) => write!(f, "{objective:.2}, not verified: {worst}"),
                None if *replayed => write!(f, "{objective:.2}, not verified on finer time steps"),
                None => write!(f, "{objective:.2}, not checked on finer time steps"),
            },
        }
    }
}

/// The schedule found by one step.
#[derive(Clone, Debug, PartialEq)]
pub struct Trial {
    /// See [`Schedule::is_verified`].
    pub verified: bool,
    /// Whether finer time steps were tried, which takes time to be left.
    pub replayed: bool,
    pub objective: f64,
    pub iterations: usize,
    pub solver_status: Option<SolverStatus>,
    /// The worst that the schedule breaks on its own time steps.
    pub worst: Option<Violation>,
}

impl Trial {
    pub(super) fn of(problem: &PreparedProblem<'_>, schedule: &Schedule) -> Self {
        let worst = (!schedule.validation.feasible)
            .then(|| problem.violations_on_steps(schedule).ok())
            .flatten()
            .and_then(|found| found.into_iter().next());
        Self {
            verified: schedule.is_verified(),
            replayed: schedule.replay.is_some(),
            objective: schedule.objective,
            iterations: schedule.iterations,
            solver_status: schedule.solver_status,
            worst,
        }
    }
}

/// A schedule that is not verified, and what it breaks.
#[derive(Clone)]
pub struct UnverifiedSchedule {
    pub schedule: Schedule,
    /// The worst first, on finer time steps if the schedule keeps every limit
    /// on its own. Empty if finer steps only change it by more than the
    /// accuracy, or there was no time to try them.
    pub violations: Vec<Violation>,
}

impl fmt::Display for UnverifiedSchedule {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Some(worst) = self.violations.first() else {
            let finer = match self.schedule.replay {
                Some(_) => "change the schedule too much",
                None => "were not checked",
            };
            return write!(f, "every limit is kept, but finer time steps {finer}");
        };
        write!(f, "{worst}")?;
        let first = (self.violations.iter()).min_by(|a, b| a.since.total_cmp(&b.since));
        match first {
            Some(first) if first.since < worst.since => {
                let time = hour(first.since);
                write!(f, ", after {} is broken at hour {time}", first.name)
            }
            _ => Ok(()),
        }
    }
}

/// The message and the other violations, rather than every trajectory.
impl fmt::Debug for UnverifiedSchedule {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")?;
        self.write_others(f)
    }
}

impl std::error::Error for UnverifiedSchedule {}

impl UnverifiedSchedule {
    fn write_others(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        const SHOWN: usize = 10;
        let others = self.violations.get(1..).unwrap_or_default();
        for violation in others.iter().take(SHOWN) {
            write!(f, "\n  {violation}")?;
        }
        match others.len().saturating_sub(SHOWN) {
            0 => Ok(()),
            more => write!(f, "\n  and {more} more"),
        }
    }
}

/// What a search without a schedule leaves behind.
#[derive(Clone, Debug, Default)]
pub struct FailedSearch {
    /// The attempt that broke its limits the least. What it breaks is a clue to
    /// what stands in the way, not a proof.
    pub nearest: Option<UnverifiedSchedule>,
    /// Upper bound on the income of every schedule on the time steps of the
    /// case, when a finite bound was found in time.
    pub upper_bound: Option<f64>,
    /// Whether the search used all of its time, so that more could help.
    pub out_of_time: bool,
    pub log: SearchLog,
}

/// Why a search returned no schedule. Each kind calls for a different response.
///
/// `Debug`, which `unwrap` and a failing `main` print, gives the message and
/// what else the nearest attempt breaks.
pub enum SolveError {
    /// The case, the options or the start are invalid.
    Input(String),
    /// Proven: no schedule keeps every limit on the operating grid and time steps
    /// of the case. Relax a limit, or divide the intervals of the grid.
    Infeasible {
        reason: String,
        search: Box<FailedSearch>,
    },
    /// Inconclusive: no attempt passed verification, but a schedule may exist.
    /// Allow more time, or look at what the nearest attempt breaks.
    NoSolution(Box<FailedSearch>),
    /// An equation or a solver library failed.
    Failed {
        cause: Error,
        search: Box<FailedSearch>,
    },
}

impl SolveError {
    /// What the search left behind, unless the input kept it from starting.
    pub fn search(&self) -> Option<&FailedSearch> {
        match self {
            Self::Input(_) => None,
            Self::Infeasible { search, .. } | Self::Failed { search, .. } => Some(search),
            Self::NoSolution(search) => Some(search),
        }
    }

    pub(super) fn new(error: Error, search: FailedSearch) -> Self {
        let search = Box::new(search);
        match error {
            Error::Input(message) => Self::Input(message),
            Error::Infeasible(reason) => Self::Infeasible { reason, search },
            Error::NoSolution(_) | Error::TimeLimit => Self::NoSolution(search),
            cause => Self::Failed { cause, search },
        }
    }
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Input(message) => write!(f, "invalid input: {message}"),
            Self::Infeasible { reason, search } => {
                write!(
                    f,
                    "no schedule on the time steps of the problem can keep every limit: {reason}"
                )?;
                search.write_nearest(f)
            }
            Self::NoSolution(search) => {
                let attempts = search.log.events.len();
                let plural = if attempts == 1 { "" } else { "s" };
                write!(
                    f,
                    "no verified schedule after {attempts} attempt{plural} in {:.1} s",
                    search.log.elapsed.as_secs_f64()
                )?;
                if search.out_of_time {
                    write!(f, ", all of the time allowed")?;
                }
                search.write_nearest(f)?;
                match search.upper_bound {
                    Some(bound) => write!(f, "; no schedule earns more than {bound:.2}"),
                    None => Ok(()),
                }
            }
            Self::Failed { cause, search } => {
                write!(f, "{cause}")?;
                search.write_nearest(f)
            }
        }
    }
}

impl fmt::Debug for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self}")?;
        match self.search().and_then(|s| s.nearest.as_ref()) {
            Some(nearest) => nearest.write_others(f),
            None => Ok(()),
        }
    }
}

/// `Display` includes the cause of `Failed`, so that `source` has none to add.
impl std::error::Error for SolveError {}

impl FailedSearch {
    fn write_nearest(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(nearest) = &self.nearest {
            return write!(f, "; in the nearest attempt, {nearest}");
        }
        let failures = self.log.events.iter().rev();
        match failures.filter_map(|e| e.result.as_ref().err()).next() {
            Some(message) => write!(f, "; the last attempt failed: {message}"),
            None => Ok(()),
        }
    }
}

/// Of a call that is no search, and leaves nothing behind.
impl From<Error> for SolveError {
    fn from(error: Error) -> Self {
        match error {
            Error::Input(message) => Self::Input(message),
            cause => Self::Failed {
                cause,
                search: Box::default(),
            },
        }
    }
}

/// How far a schedule lies outside its limits, relative to their scales: on
/// its own time steps, or on finer ones if it keeps them there.
pub(super) fn excess(schedule: &Schedule) -> f64 {
    let size = |v: &crate::Validation| {
        (v.operating_limits)
            .max(v.water_balance)
            .max(v.pressure_balance / HEAD)
    };
    let own = size(&schedule.validation);
    match &schedule.replay {
        Some(replay) if schedule.validation.feasible => own.max(size(&replay.validation)),
        _ => own,
    }
}
