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
    Controls, Error, InflowValues, Limit, ObjectiveBound, Schedule, ScheduleCase,
    SchedulingProblem, SolveOptions, TimeAccuracy,
};

pyo3::import_exception!(straum._errors, InputError);
pyo3::import_exception!(straum._errors, InfeasibleError);
pyo3::import_exception!(straum._errors, NoSolutionError);
pyo3::import_exception!(straum._errors, GapNotReachedError);
pyo3::import_exception!(straum._errors, TimeLimitError);
pyo3::import_exception!(straum._errors, NumericalError);

fn raise(error: Error) -> PyErr {
    let message = error.to_string();
    match error {
        Error::Input(message) => InputError::new_err(message),
        Error::Infeasible(message) => InfeasibleError::new_err(message),
        Error::NoSolution(_) => NoSolutionError::new_err(message),
        Error::TimeLimit => TimeLimitError::new_err(message),
        _ => NumericalError::new_err(message),
    }
}
fn malformed(error: serde_json::Error) -> PyErr {
    InputError::new_err(error.to_string())
}

/// Run a long computation on its own thread, so that an interrupt reaches
/// Python at once. The core cannot be cancelled: after an interrupt the thread
/// continues without a reader until its time limit.
fn interruptible<T: Send + 'static>(
    py: Python<'_>,
    work: impl FnOnce() -> Result<T, Error> + Send + 'static,
) -> PyResult<T> {
    let (sender, receiver) = mpsc::channel();
    thread::Builder::new()
        .name("straum".into())
        .stack_size(16 << 20)
        .spawn(move || sender.send(work()).ok())?;
    let receiver = std::sync::Mutex::new(receiver);
    loop {
        let wait = || {
            let receiver = receiver.lock().unwrap();
            receiver.recv_timeout(Duration::from_millis(50))
        };
        match py.detach(wait) {
            Ok(result) => return result.map_err(raise),
            Err(mpsc::RecvTimeoutError::Timeout) => py.check_signals()?,
            Err(mpsc::RecvTimeoutError::Disconnected) => {
                return Err(NumericalError::new_err("the solver stopped unexpectedly"));
            }
        }
    }
}

/// Windows in hours and the measure in each.
type Measured = (Vec<(f64, f64)>, Vec<f64>);

/// Values by reservoir and interval.
type Prices = BTreeMap<String, Vec<f64>>;

/// A schedule with the problem that it solves.
#[pyclass(frozen, module = "straum._native")]
struct Solution {
    problem: SchedulingProblem<'static>,
    schedule: Schedule,
    bound: Option<ObjectiveBound>,
}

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
        let converged = s.time_error.as_ref().is_some_and(|e| e.converged());
        Ok(json!({
            "objective": s.objective,
            "grid": s.operating_grid,
            "verified": s.validation.feasible && converged,
            "limits": s.limits,
            "income": self.problem.objective_components(s).map_err(raise)?,
            "bound": self.bound,
            "reserves": reserves,
        })
        .to_string())
    }

    /// The case after carrying out the schedule until an operating boundary, as JSON.
    fn restart_case(slf: Py<Self>, py: Python<'_>, time: f64) -> PyResult<String> {
        let case = interruptible(py, move || {
            let solution = slf.get();
            solution.problem.restart_case(&solution.schedule, time)
        })?;
        serde_json::to_string(&case).map_err(malformed)
    }

    /// Value of one more m³ of inflow by reservoir and interval, if the
    /// schedule is stationary, and the stationarity residual.
    fn inflow_values(
        slf: Py<Self>,
        py: Python<'_>,
        seconds: f64,
    ) -> PyResult<(Option<Prices>, f64)> {
        let options = SolveOptions {
            time_limit: seconds,
            ..Default::default()
        };
        let solution = slf.clone_ref(py);
        let values: InflowValues = interruptible(py, move || {
            let solution = solution.get();
            solution.problem.inflow_values(&solution.schedule, &options)
        })?;
        let reservoirs = slf.get().problem.case().system.reservoirs.iter();
        let named = |rows: &[Vec<f64>]| {
            let names = reservoirs.map(|r| r.name.clone());
            names.zip(rows.iter().cloned()).collect()
        };
        Ok((values.prices().map(named), values.stationarity_residual()))
    }
}

/// Solve a case. A starting schedule, whose times map by `t_case = t_start + shift`
/// (`shift = origin_start - origin_case`), supplies controls where the horizons overlap.
#[pyfunction]
#[pyo3(signature = (case, *, seconds, gap=None, accuracy=None, start=None, shift=0.0))]
fn solve(
    py: Python<'_>,
    case: &str,
    seconds: f64,
    gap: Option<f64>,
    accuracy: Option<&str>,
    start: Option<&Bound<'_, Solution>>,
    shift: f64,
) -> PyResult<Solution> {
    let case: ScheduleCase = serde_json::from_str(case).map_err(malformed)?;
    let time_accuracy: TimeAccuracy = accuracy
        .map(serde_json::from_str)
        .transpose()
        .map_err(malformed)?
        .unwrap_or_default();
    let options = SolveOptions {
        time_limit: seconds,
        time_accuracy,
        ..Default::default()
    };
    let controls = start.map(|s| {
        let start = s.get();
        let controls = start.schedule.controls()?;
        controls.for_case(start.problem.case(), &case, shift)
    });
    let controls = controls.transpose().map_err(raise)?;
    // An ordinary solve gives a schedule, a solve with a gap a report.
    let (problem, solved, report) = interruptible(py, move || {
        let mut problem = SchedulingProblem::from_owned(case)?;
        if let Some(controls) = controls {
            problem.start_from(controls)?;
        }
        Ok(match gap {
            Some(gap) => {
                let report = problem.solve_with_gap(&options, gap)?;
                (problem, None, Some(report))
            }
            None => {
                let schedule = problem.solve(&options)?.schedule;
                (problem, Some(schedule), None)
            }
        })
    })?;
    let (schedule, bound) = match (solved, report) {
        (Some(schedule), _) => (schedule, None),
        (None, None) => unreachable!("every solve returns a schedule or a report"),
        (None, Some(report)) => {
            let gap = gap.unwrap_or_default();
            let Some(result) = report.verified else {
                let message = match report.upper_bound {
                    Some(upper) => format!("no verified schedule for upper bound {upper}"),
                    None => "no verified schedule".into(),
                };
                return Err(NoSolutionError::new_err(message));
            };
            let Some(bound) = result.bound else {
                let message = format!(
                    "time limit passed before an upper bound was found for requested gap {gap}"
                );
                return Err(GapNotReachedError::new_err((
                    message,
                    None::<f64>,
                    None::<f64>,
                )));
            };
            let found = bound.relative_gap;
            if found.is_nan() || found > gap {
                let message = format!("objective gap {found} exceeds requested {gap}");
                return Err(GapNotReachedError::new_err((
                    message,
                    Some(found),
                    Some(bound.upper_bound),
                )));
            }
            (result.schedule, Some(bound))
        }
    };
    Ok(Solution {
        problem,
        schedule,
        bound,
    })
}

/// Prepare a case, which finds all input errors, without solving it.
#[pyfunction]
fn check(py: Python<'_>, case: &str) -> PyResult<()> {
    let case: ScheduleCase = serde_json::from_str(case).map_err(malformed)?;
    py.detach(|| SchedulingProblem::from_owned(case).map(drop))
        .map_err(raise)
}

/// Simulate prescribed controls without optimizing.
#[pyfunction]
fn simulate(py: Python<'_>, case: &str, controls: &str) -> PyResult<Solution> {
    let case: ScheduleCase = serde_json::from_str(case).map_err(malformed)?;
    let controls: Controls = serde_json::from_str(controls).map_err(malformed)?;
    interruptible(py, move || {
        let problem = SchedulingProblem::from_owned(case)?;
        let mut schedule = problem.reconstruct(&controls)?;
        let (_, error) = problem.validate_replay(&schedule, &TimeAccuracy::default())?;
        schedule.time_error = Some(error);
        Ok(Solution {
            problem,
            schedule,
            bound: None,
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
    use super::{Solution, check, circle, simulate, solve};
}
