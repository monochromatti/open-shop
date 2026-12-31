//! Native kernel of the Python package.
//!
//! The Python layer states a case in the serialized form of
//! [`straum::ScheduleCase`] and reads schedules with limits without bounds.
//! It owns the expressions, calendar time and tables; this module owns the
//! prepared problem and its schedule. Times are hours in the clock of the case.

use pyo3::prelude::*;
use serde_json::json;
use std::{collections::BTreeMap, sync::mpsc, thread, time::Duration};
use straum::{
    BoundScope, Controls, Error, FailedSearch, Limit, ObjectiveBound, Problem, Schedule,
    ScheduleCase, SearchEvent, SearchLog, SearchStep, SolveError, SolveOptions, TimeAccuracy,
};

pyo3::import_exception!(straum._errors, InputError);
pyo3::import_exception!(straum._errors, InfeasibleError);
pyo3::import_exception!(straum._errors, NoSolutionError);
pyo3::import_exception!(straum._errors, NumericalError);

fn raise(error: Error) -> PyErr {
    let message = error.to_string();
    match error {
        Error::Input(message) => InputError::new_err(message),
        Error::Infeasible(message) => InfeasibleError::new_err(message),
        Error::NoSolution(_) | Error::TimeLimit => NoSolutionError::new_err(message),
        _ => NumericalError::new_err(message),
    }
}
fn malformed(error: serde_json::Error) -> PyErr {
    InputError::new_err(error.to_string())
}

/// One step of a search: seconds, kind of step, objective of the schedule that
/// it found, whether that is verified, and all of it as one line.
type Event = (f64, &'static str, Option<f64>, bool, String);

fn event(event: &SearchEvent) -> Event {
    let step = match event.step {
        SearchStep::WarmStart => "warm start",
        SearchStep::Dispatch => "dispatch",
        SearchStep::Refinement => "refinement",
    };
    let trial = event.result.as_ref().ok();
    (
        event.elapsed.as_secs_f64(),
        step,
        trial.map(|t| t.objective),
        trial.is_some_and(|t| t.verified),
        event.to_string(),
    )
}
fn events(log: &SearchLog) -> Vec<Event> {
    log.events.iter().map(event).collect()
}

/// What a failed search leaves behind, as the arguments of an exception.
fn raise_failed(problem: Problem<'static>, error: SolveError) -> PyErr {
    let message = error.to_string();
    let evidence = |search: Box<FailedSearch>| {
        let FailedSearch {
            nearest,
            upper_bound,
            out_of_time,
            log,
        } = *search;
        let steps = events(&log);
        let nearest = nearest.map(|attempt| Solution {
            problem,
            schedule: attempt.schedule,
            bound: Err("the search found no verified schedule".into()),
            log,
        });
        (message, nearest, upper_bound, out_of_time, steps)
    };
    match error {
        SolveError::Input(message) => InputError::new_err(message),
        SolveError::Infeasible { search, .. } => InfeasibleError::new_err(evidence(search)),
        SolveError::NoSolution(search) => NoSolutionError::new_err(evidence(search)),
        SolveError::Failed { search, .. } => NumericalError::new_err(evidence(search)),
    }
}

/// Run a long computation on its own thread, so that an interrupt reaches
/// Python at once. The core cannot be cancelled: after an interrupt the thread
/// continues without a reader until its time limit.
fn interruptible<T: Send + 'static>(
    py: Python<'_>,
    work: impl FnOnce() -> Result<T, Error> + Send + 'static,
) -> PyResult<T> {
    watched(py, |_| work(), |_| Ok(()))?.map_err(raise)
}

/// What the thread of a computation sends.
enum Message<T> {
    Event(Event),
    Result(T),
}

/// Like `interruptible`, and pass on the events that `work` sends to `hear`.
fn watched<T: Send + 'static>(
    py: Python<'_>,
    work: impl FnOnce(&mpsc::Sender<Message<T>>) -> T + Send + 'static,
    hear: impl Fn(Event) -> PyResult<()>,
) -> PyResult<T> {
    let (sender, receiver) = mpsc::channel();
    thread::Builder::new()
        .name("straum".into())
        .stack_size(16 << 20)
        .spawn(move || {
            let result = work(&sender);
            sender.send(Message::Result(result)).ok()
        })?;
    let receiver = std::sync::Mutex::new(receiver);
    loop {
        let wait = || {
            let receiver = receiver.lock().unwrap();
            receiver.recv_timeout(Duration::from_millis(50))
        };
        match py.detach(wait) {
            Ok(Message::Result(result)) => return Ok(result),
            Ok(Message::Event(event)) => hear(event)?,
            Err(mpsc::RecvTimeoutError::Timeout) => {}
            Err(mpsc::RecvTimeoutError::Disconnected) => {
                return Err(NumericalError::new_err("the solver stopped unexpectedly"));
            }
        }
        py.check_signals()?;
    }
}

/// Windows in hours and the measure in each.
type Measured = (Vec<(f64, f64)>, Vec<f64>);

/// A schedule with the problem that it solves.
#[pyclass(frozen, module = "straum._native")]
struct Solution {
    problem: Problem<'static>,
    schedule: Schedule,
    /// Or why there is none.
    bound: Result<ObjectiveBound, String>,
    log: SearchLog,
}

/// Name, hour, first hour, distance, unit and relative distance.
type Violation = (String, f64, f64, f64, &'static str, f64);

#[pymethods]
impl Solution {
    /// What limits without bounds, given as JSON, report of the schedule.
    fn observe(&self, limits: &str) -> PyResult<Vec<Measured>> {
        let limits: Vec<Limit> = serde_json::from_str(limits).map_err(malformed)?;
        let outcomes = self
            .problem
            .observe(&self.schedule, &limits)
            .map_err(raise)?;
        let pairs =
            |o: straum::LimitOutcome| (o.windows.iter().map(|w| (w[0], w[1])).collect(), o.values);
        Ok(outcomes.into_iter().map(pairs).collect())
    }

    /// What the schedule breaks, the worst first.
    fn violations(slf: Py<Self>, py: Python<'_>) -> PyResult<Vec<Violation>> {
        let found = interruptible(py, move || {
            let solution = slf.get();
            solution.problem.violations(&solution.schedule)
        })?;
        Ok((found.into_iter())
            .map(|v| (v.name, v.time, v.since, v.amount, v.unit, v.relative))
            .collect())
    }

    /// The steps of the search that found the schedule.
    fn log(&self) -> Vec<Event> {
        events(&self.log)
    }

    /// Everything except trajectories, as JSON.
    fn summary(&self) -> PyResult<String> {
        let s = &self.schedule;
        let groups = &self.problem.case().reserve_groups;
        let reserves: BTreeMap<_, _> = s
            .reserves
            .iter()
            .flat_map(|r| {
                groups.iter().enumerate().map(|(k, group)| {
                    let row = json!({
                        "units": group.units,
                        "up": r.capacity.up[k],
                        "down": r.capacity.down[k],
                        "up_shortfall": r.up_shortfall[k],
                        "down_shortfall": r.down_shortfall[k],
                    });
                    (&group.name, row)
                })
            })
            .collect();
        Ok(json!({
            "objective": s.objective,
            "grid": s.operating_grid,
            "verified": s.is_verified(),
            "limits": s.limits,
            "income": self.problem.objective_components(s).map_err(raise)?,
            "bound": self.bound.as_ref().ok(),
            "bound_failure": self.bound.as_ref().err(),
            "reserves": reserves,
        })
        .to_string())
    }

    /// Upper bound and relative gap on the time steps of the schedule. None without
    /// a finite bound in time.
    fn find_bound(
        slf: Py<Self>,
        py: Python<'_>,
        seconds: f64,
    ) -> PyResult<Option<(f64, Option<f64>)>> {
        interruptible(py, move || {
            let solution = slf.get();
            let problem = solution.problem.with_steps_of(&solution.schedule)?;
            match problem.objective_bound(&solution.schedule, BoundScope::Case, seconds) {
                Ok(bound) => Ok(Some((bound.upper_bound, bound.gap.map(|g| g.relative)))),
                Err(Error::TimeLimit | Error::NoSolution(_)) => Ok(None),
                Err(error) => Err(error),
            }
        })
    }

    /// The case after carrying out the schedule until an operating boundary, as JSON.
    fn restart_case(slf: Py<Self>, py: Python<'_>, time: f64) -> PyResult<String> {
        let case = interruptible(py, move || {
            let solution = slf.get();
            solution.problem.restart_case(&solution.schedule, time)
        })?;
        serde_json::to_string(&case).map_err(malformed)
    }
}

/// Solve a case. A starting schedule, whose times map by `t_case = t_start + shift`
/// (`shift = origin_start - origin_case`), supplies controls where the horizons overlap.
/// `progress` is called with each step of the search as it finishes.
#[pyfunction]
#[pyo3(signature = (case, *, seconds, gap=None, accuracy=None, start=None, shift=0.0, progress=None))]
#[allow(clippy::too_many_arguments)]
fn solve(
    py: Python<'_>,
    case: &str,
    seconds: f64,
    gap: Option<f64>,
    accuracy: Option<&str>,
    start: Option<&Bound<'_, Solution>>,
    shift: f64,
    progress: Option<&Bound<'_, PyAny>>,
) -> PyResult<Solution> {
    let case: ScheduleCase = serde_json::from_str(case).map_err(malformed)?;
    let time_accuracy: TimeAccuracy = accuracy
        .map(serde_json::from_str)
        .transpose()
        .map_err(malformed)?
        .unwrap_or_default();
    let options = SolveOptions {
        time_limit: seconds,
        max_relative_gap: gap,
        time_accuracy,
        ..Default::default()
    };
    let start = start.map(|s| {
        let earlier = s.get();
        (earlier.problem).start_for(&earlier.schedule, &case, shift)
    });
    let start = start.transpose().map_err(raise)?;
    let watching = progress.is_some();
    let work = move |sender: &mpsc::Sender<Message<Result<_, Error>>>| {
        let problem = Problem::from_owned(case)?;
        let mut search = problem.search(&options);
        if let Some(start) = start {
            search = search.start(start);
        }
        if watching {
            search = search.progress(|e| drop(sender.send(Message::Event(event(e)))));
        }
        let result = search.run();
        Ok((problem, result))
    };
    let hear = |event| progress.map_or(Ok(()), |f| f.call1((event,)).map(drop));
    let (problem, result) = watched(py, work, hear)?.map_err(raise)?;
    match result {
        Ok(solution) => Ok(Solution {
            problem,
            schedule: solution.schedule.into_inner(),
            bound: solution.bound,
            log: solution.log,
        }),
        Err(error) => Err(raise_failed(problem, error)),
    }
}

/// Prepare a case, which finds all input errors, without solving it.
#[pyfunction]
fn check(py: Python<'_>, case: &str) -> PyResult<()> {
    let case: ScheduleCase = serde_json::from_str(case).map_err(malformed)?;
    py.detach(|| Problem::from_owned(case).map(drop))
        .map_err(raise)
}

/// Cuts through sampled incomes as (income, volume, slope per m³), and how far each
/// sample lies below them.
#[pyfunction]
#[allow(clippy::type_complexity)]
fn cuts_from_incomes(
    reservoir: &str,
    volumes: Vec<f64>,
    incomes: Vec<f64>,
) -> PyResult<(Vec<(f64, f64, f64)>, Vec<f64>)> {
    let found = straum::cuts_from_incomes(reservoir, &volumes, &incomes).map_err(raise)?;
    let cuts = found.cuts.iter().map(|cut| {
        let c = cut.storage[reservoir];
        (cut.rhs, 1e6 * c.reference_mm3, c.value_per_mm3 / 1e6)
    });
    Ok((cuts.collect(), found.excess))
}

/// Simulate prescribed controls without optimizing.
#[pyfunction]
fn simulate(py: Python<'_>, case: &str, controls: &str) -> PyResult<Solution> {
    let case: ScheduleCase = serde_json::from_str(case).map_err(malformed)?;
    let controls: Controls = serde_json::from_str(controls).map_err(malformed)?;
    interruptible(py, move || {
        let problem = Problem::from_owned(case)?;
        let schedule = problem.reconstruct(&controls)?;
        let checked = problem.verify(&schedule, &TimeAccuracy::default())?;
        Ok(Solution {
            problem,
            schedule: checked.map_or_else(|broken| broken.schedule, |s| s.into_inner()),
            bound: Err("a simulation has no bound".into()),
            log: SearchLog::default(),
        })
    })
}

/// Hydraulic data of a section, as JSON.
#[pyfunction]
fn circle(diameter: f64) -> PyResult<String> {
    let section = straum::Section::circle(diameter).map_err(raise)?;
    serde_json::to_string(&section).map_err(malformed)
}

#[pymodule]
mod _native {
    #[pymodule_export]
    use super::{Solution, check, circle, cuts_from_incomes, simulate, solve};
}
