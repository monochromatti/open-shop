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
    BoundScope, Controls, DayForecast, Error, FailedSearch, FutureError, Limit, ObjectiveBound,
    Persistence, Problem, SampledIncome, Schedule, ScheduleCase, SearchEvent, SearchLog,
    SearchStep, SolveError, SolveOptions, StorageSamples, TimeAccuracy,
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
    watched(py, |_| work(), |_: Event| Ok(()))?.map_err(raise)
}

/// What the thread of a computation sends.
enum Message<T, E = Event> {
    Event(E),
    Result(T),
}

/// Like `interruptible`, and pass on the events that `work` sends to `hear`.
fn watched<T: Send + 'static, E: Send + 'static>(
    py: Python<'_>,
    work: impl FnOnce(&mpsc::Sender<Message<T, E>>) -> T + Send + 'static,
    hear: impl Fn(E) -> PyResult<()>,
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

/// Upper bound, with the relative and the absolute gap.
type FoundBound = (f64, Option<(f64, f64)>);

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

    /// Upper bound and gaps on the time steps of the schedule. None without
    /// a finite bound in time.
    fn find_bound(slf: Py<Self>, py: Python<'_>, seconds: f64) -> PyResult<Option<FoundBound>> {
        interruptible(py, move || {
            let solution = slf.get();
            let problem = solution.problem.with_steps_of(&solution.schedule)?;
            match problem.objective_bound(&solution.schedule, BoundScope::Case, seconds) {
                Ok(bound) => Ok(Some((
                    bound.upper_bound,
                    bound.gap.map(|g| (g.relative, g.absolute)),
                ))),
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

fn options(
    seconds: f64,
    gap: Option<f64>,
    absolute_gap: Option<f64>,
    accuracy: Option<&str>,
) -> PyResult<SolveOptions> {
    let time_accuracy: Option<TimeAccuracy> = accuracy
        .map(serde_json::from_str)
        .transpose()
        .map_err(malformed)?;
    Ok(SolveOptions {
        time_limit: seconds,
        max_relative_gap: gap,
        max_absolute_gap: absolute_gap,
        time_accuracy: time_accuracy.unwrap_or_default(),
        ..Default::default()
    })
}

/// Solve a case. A starting schedule, whose times map by `t_case = t_start + shift`
/// (`shift = origin_start - origin_case`), supplies controls where the horizons overlap.
/// `progress` is called with each step of the search as it finishes.
#[pyfunction]
#[pyo3(signature = (case, *, seconds, gap=None, absolute_gap=None, accuracy=None, start=None, shift=0.0, progress=None))]
#[allow(clippy::too_many_arguments)]
fn solve(
    py: Python<'_>,
    case: &str,
    seconds: f64,
    gap: Option<f64>,
    absolute_gap: Option<f64>,
    accuracy: Option<&str>,
    start: Option<&Bound<'_, Solution>>,
    shift: f64,
    progress: Option<&Bound<'_, PyAny>>,
) -> PyResult<Solution> {
    let case: ScheduleCase = serde_json::from_str(case).map_err(malformed)?;
    let options = options(seconds, gap, absolute_gap, accuracy)?;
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

/// Income at some volumes, and the volume and the value of a m³ of each reservoir.
type Cut = (f64, Vec<(f64, f64)>);
/// Cuts, and how far each sample lies below them.
type Cuts = (Vec<Cut>, Vec<f64>);

fn plain(found: &SampledIncome, reservoirs: &[String]) -> Cuts {
    let cuts = found.cuts.iter().map(|cut| {
        let slopes = reservoirs.iter().map(|name| {
            let c = cut.storage[name];
            (1e6 * c.reference_mm3, c.value_per_mm3 / 1e6)
        });
        (cut.rhs, slopes.collect())
    });
    (cuts.collect(), found.excess.clone())
}

/// Cuts through incomes sampled at volumes of all reservoirs.
#[pyfunction]
fn cuts_from_incomes(
    reservoirs: Vec<String>,
    volumes: Vec<Vec<f64>>,
    incomes: Vec<f64>,
) -> PyResult<Cuts> {
    let found = straum::cuts_from_incomes(&reservoirs, &volumes, &incomes).map_err(raise)?;
    Ok(plain(&found, &reservoirs))
}

/// Score of an outcome in a forecast, given as JSON, and the mean of the forecast.
#[pyfunction]
fn score(forecast: &str, outcome: Vec<f64>) -> PyResult<(f64, f64)> {
    let forecast: DayForecast = serde_json::from_str(forecast).map_err(malformed)?;
    let score = forecast.score(&outcome).map_err(raise)?;
    Ok((score, forecast.mean().map_err(raise)?))
}

type Matrices = Vec<Vec<Vec<f64>>>;

/// Correlations of scores by morning, day and quantity: within each day, and to the next.
#[pyfunction]
fn persistence(scores: Matrices) -> PyResult<(Matrices, Matrices)> {
    let found = Persistence::from_scores(&scores).map_err(raise)?;
    Ok((found.same_day, found.next_day))
}

/// States of the days ahead and the probabilities between them.
#[pyclass(frozen, module = "straum._native")]
struct Outlook(straum::Outlook);

#[pymethods]
impl Outlook {
    /// `forecasts` holds a list of forecasts by quantity for each day, as JSON.
    #[new]
    fn new(
        forecasts: &str,
        bands: Vec<Vec<f64>>,
        same_day: Matrices,
        next_day: Matrices,
    ) -> PyResult<Self> {
        let forecasts: Vec<Vec<DayForecast>> =
            serde_json::from_str(forecasts).map_err(malformed)?;
        let persistence = Persistence { same_day, next_day };
        let found = straum::Outlook::new(&forecasts, &bands, &persistence);
        found.map(Self).map_err(raise)
    }

    fn states(&self) -> usize {
        self.0.states()
    }

    fn initial(&self) -> Vec<f64> {
        self.0.initial.clone()
    }

    fn transitions(&self) -> Matrices {
        self.0.transitions.clone()
    }

    /// Values of each quantity over a day in a state.
    fn courses(&self, day: usize, state: usize) -> Vec<Vec<f64>> {
        let courses = self.0.courses(day, state);
        courses.into_iter().map(<[f64]>::to_vec).collect()
    }
}

fn raise_future(error: FutureError) -> PyErr {
    let message = error.to_string();
    let evidence = |search: &FailedSearch| {
        let nearest: Option<Solution> = None;
        let steps = events(&search.log);
        (
            message.clone(),
            nearest,
            search.upper_bound,
            search.out_of_time,
            steps,
        )
    };
    match &error {
        FutureError::Input(message) => InputError::new_err(message.clone()),
        FutureError::Stopped => NumericalError::new_err(message),
        FutureError::Solve { error, .. } => match error {
            SolveError::Input(_) => InputError::new_err(message),
            SolveError::Infeasible { search, .. } => InfeasibleError::new_err(evidence(search)),
            SolveError::NoSolution(search) => NoSolutionError::new_err(evidence(search)),
            SolveError::Failed { search, .. } => NumericalError::new_err(evidence(search)),
        },
    }
}

/// Cuts for tonight; cuts after each later day, by state; incomes by day, state and
/// sample; the largest gap; and the number of schedules without one.
type Future = (Cuts, Vec<Vec<Cuts>>, Matrices, f64, usize);

/// Value of the water before the days of an outlook. `cases` are JSON by day and state.
/// `progress` receives the numbers of finished and of all schedules.
#[pyfunction]
#[pyo3(signature = (cases, outlook, reservoirs, volumes, transit_to, *, seconds, gap=None,
    absolute_gap=None, accuracy=None, progress=None))]
#[allow(clippy::too_many_arguments)]
fn value_future(
    py: Python<'_>,
    cases: Vec<Vec<String>>,
    outlook: &Bound<'_, Outlook>,
    reservoirs: Vec<String>,
    volumes: Vec<Vec<f64>>,
    transit_to: BTreeMap<String, String>,
    seconds: f64,
    gap: Option<f64>,
    absolute_gap: Option<f64>,
    accuracy: Option<&str>,
    progress: Option<&Bound<'_, PyAny>>,
) -> PyResult<Future> {
    let options = options(seconds, gap, absolute_gap, accuracy)?;
    let read = |text: &String| serde_json::from_str(text).map_err(malformed);
    let cases: Vec<Vec<ScheduleCase>> = (cases.iter())
        .map(|day| day.iter().map(read).collect())
        .collect::<PyResult<_>>()?;
    let outlook = outlook.get().0.clone();
    let samples = StorageSamples {
        reservoirs: reservoirs.clone(),
        volumes,
        transit_to,
    };
    let work = move |sender: &mpsc::Sender<Message<_, (usize, usize)>>| {
        // Without a listener after an interrupt, the remaining days are not solved.
        let heard = |done, all| sender.send(Message::Event((done, all))).is_ok();
        straum::value_future(&cases, &outlook, &samples, &options, &heard)
    };
    let hear = |step| progress.map_or(Ok(()), |f| f.call1(step).map(drop));
    let found = watched(py, work, hear)?.map_err(raise_future)?;
    let tonight = SampledIncome {
        cuts: found.tonight.slices[0].cuts.clone(),
        excess: found.excess,
    };
    let row = |row: &Vec<SampledIncome>| row.iter().map(|c| plain(c, &reservoirs)).collect();
    Ok((
        plain(&tonight, &reservoirs),
        found.later.iter().map(row).collect(),
        found.incomes,
        found.largest_gap,
        found.unknown_gaps,
    ))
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
    use super::{
        Outlook, Solution, check, circle, cuts_from_incomes, persistence, score, simulate, solve,
        value_future,
    };
}
