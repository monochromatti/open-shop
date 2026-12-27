//! Native kernel of the Python package.
//!
//! The Python layer states a case in the serialized form of
//! [`openshop::ScheduleCase`] and reads trajectories by the name of an object.
//! It owns the expressions, calendar time and tables; this module owns the
//! prepared problem and its schedule. Times are hours in the clock of the case.

use openshop::{
    Controls, Error, HydroSystem, InflowValues, ObjectiveBound, Schedule, ScheduleCase,
    SchedulingProblem, SolveOptions, TimeAccuracy,
};
use pyo3::prelude::*;
use serde_json::json;
use std::{collections::BTreeMap, sync::mpsc, thread, time::Duration};

pyo3::import_exception!(openshop._errors, InputError);
pyo3::import_exception!(openshop._errors, InfeasibleError);
pyo3::import_exception!(openshop._errors, NoSolutionError);
pyo3::import_exception!(openshop._errors, GapNotReachedError);
pyo3::import_exception!(openshop._errors, TimeLimitError);
pyo3::import_exception!(openshop._errors, NumericalError);

fn raise(error: Error) -> PyErr {
    let message = error.to_string();
    match error {
        Error::Input(message) => InputError::new_err(message),
        Error::Infeasible(message) => InfeasibleError::new_err(message),
        Error::NoSolution(_) => NoSolutionError::new_err(message),
        Error::GapNotReached {
            gap, upper_bound, ..
        } => GapNotReachedError::new_err((message, gap, upper_bound)),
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
        .name("openshop".into())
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

/// Edges in hours and the values between them, or at them if there are as many.
type Course = (Vec<f64>, Vec<f64>);

/// Values by reservoir and interval.
type Prices = BTreeMap<String, Vec<f64>>;

/// A schedule with the problem that it solves.
#[pyclass(frozen, module = "openshop._native")]
struct Solution {
    problem: SchedulingProblem<'static>,
    schedule: Schedule,
    bound: Option<ObjectiveBound>,
}

fn row<'a>(mut names: impl Iterator<Item = &'a String>, name: &str) -> PyResult<usize> {
    names
        .position(|n| n == name)
        .ok_or_else(|| InputError::new_err(format!("the schedule has no object named {name}")))
}

impl Solution {
    fn course(&self, kind: &str, name: &str) -> PyResult<Course> {
        let (system, s, time) = (
            &self.problem.case().system,
            &self.schedule,
            &self.schedule.time,
        );
        let object = |group: &str| match group {
            "unit" => row(system.units.iter().map(|x| &x.name), name),
            "plant" => row(system.plants.iter().map(|x| &x.name), name),
            "tunnel" => row(system.tunnels.iter().map(|x| &x.name), name),
            "river" => row(system.rivers.iter().map(|x| &x.name), name),
            _ => row(system.reservoirs.iter().map(|x| &x.name), name),
        };
        let held = |row: Vec<f64>| (s.operating_grid.clone(), row);
        Ok(match kind {
            "unit.flow" => {
                let g = object("unit")?;
                (time.unit_flow(g).into(), s.unit_flow[g].clone())
            }
            "unit.power" => {
                let g = object("unit")?;
                (time.unit_power(g).into(), s.unit_power[g].clone())
            }
            "plant.flow" => {
                let p = object("plant")?;
                (time.plant(p).into(), s.plant_flow[p].clone())
            }
            "plant.power" => {
                let p = object("plant")?;
                (time.plant(p).into(), s.plant_power[p].clone())
            }
            "tunnel.flow" => {
                let e = object("tunnel")?;
                (time.tunnel(e).into(), s.tunnel_flow[e].clone())
            }
            "river.flow" => {
                let r = object("river")?;
                (time.river_arrival(r).into(), s.river_release[r].clone())
            }
            "river.arrival" => {
                let r = object("river")?;
                let edges = time.river_arrival(r);
                let volumes = s.river_arrival_volume[r].iter().zip(edges.windows(2));
                let rates = volumes.map(|(v, t)| v / (3600. * (t[1] - t[0])));
                (edges.into(), rates.collect())
            }
            "river.storage" => {
                let r = object("river")?;
                (time.river_arrival(r).into(), s.river_storage[r].clone())
            }
            "reservoir.storage" => {
                let r = object("reservoir")?;
                (time.node(r).into(), s.storage[r].clone())
            }
            "reservoir.level" => {
                let r = object("reservoir")?;
                // A simulation can empty a reservoir below its level curve.
                let level = |v: &f64| system.reservoirs[r].level.trial_level(*v);
                (
                    time.node(r).into(),
                    s.storage[r].iter().map(level).collect(),
                )
            }
            "junction.level" => {
                let j = (system.junctions().iter())
                    .position(|n| *n == name)
                    .ok_or_else(|| InputError::new_err(format!("no junction {name}")))?;
                let node = system.reservoirs.len() + j;
                (time.node(node).into(), s.head[node].clone())
            }
            "boundary.level" => {
                let b = row(system.boundaries.iter().map(|x| &x.name), name)?;
                let level = |t: &f64| system.boundaries[b].head.at(*t).unwrap_or(f64::NAN);
                let starts = &s.operating_grid[..s.operating_grid.len() - 1];
                held(starts.iter().map(level).collect())
            }
            "unit.running" | "plant.running" => {
                let states = s.controls().map_err(raise)?.commitment;
                let members = |g: &usize| {
                    let unit = &system.units[*g];
                    (if kind == "unit.running" {
                        &unit.name
                    } else {
                        &unit.plant
                    }) == name
                };
                let members: Vec<usize> = (0..system.units.len()).filter(members).collect();
                let on = |t: usize| members.iter().any(|&g| states[g][t]);
                let intervals = s.operating_grid.len() - 1;
                held((0..intervals).map(|t| f64::from(u8::from(on(t)))).collect())
            }
            "tunnel.opening" => {
                let e = object("tunnel")?;
                held(s.controls().map_err(raise)?.tunnel_opening.swap_remove(e))
            }
            _ => return Err(InputError::new_err(format!("unknown quantity {kind}"))),
        })
    }

    /// The remaining controls on the operating grid of another case. Beyond the
    /// end of this schedule its last decisions are held.
    fn controls_on(&self, case: &ScheduleCase, shift: f64) -> Result<Controls, Error> {
        let (old, from, to) = (
            self.schedule.controls()?,
            &self.problem.case().system,
            &case.system,
        );
        let edges = &self.schedule.operating_grid;
        let columns: Vec<usize> = (case.grid[..case.grid.len() - 1].iter())
            .map(|t| {
                let k = edges.partition_point(|e| e + shift <= *t);
                k.saturating_sub(1).min(edges.len() - 2)
            })
            .collect();
        let units = |s: &HydroSystem| s.units.iter().map(|x| x.name.clone()).collect();
        let rivers = |s: &HydroSystem| s.rivers.iter().map(|x| x.name.clone()).collect();
        let tunnels = |s: &HydroSystem| s.tunnels.iter().map(|x| x.name.clone()).collect();
        Ok(Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: map_rows(&old.commitment, units(from), units(to), &columns)?,
            unit_flow: map_rows(&old.unit_flow, units(from), units(to), &columns)?,
            river_withdrawal: map_rows(&old.river_withdrawal, rivers(from), rivers(to), &columns)?,
            tunnel_opening: map_rows(&old.tunnel_opening, tunnels(from), tunnels(to), &columns)?,
        })
    }
}

/// Select rows by name and columns by index.
fn map_rows<T: Copy>(
    rows: &[Vec<T>],
    from: Vec<String>,
    to: Vec<String>,
    columns: &[usize],
) -> Result<Vec<Vec<T>>, Error> {
    to.iter()
        .map(|name| {
            let row = (from.iter().position(|n| n == name))
                .ok_or_else(|| Error::Input(format!("the starting schedule has no {name}")))?;
            Ok(columns.iter().map(|&k| rows[row][k]).collect())
        })
        .collect()
}

#[pymethods]
impl Solution {
    /// Course of one quantity on its own time partition.
    fn trajectory(&self, kind: &str, name: &str) -> PyResult<Course> {
        self.course(kind, name)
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
    fn carry_out(slf: Py<Self>, py: Python<'_>, time: f64) -> PyResult<String> {
        let case = interruptible(py, move || {
            let solution = slf.get();
            solution.problem.carry_out(&solution.schedule, time)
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

/// Solve a case. A starting schedule, whose clock runs `shift` hours behind
/// that of the case, supplies controls where the horizons overlap.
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
    let controls = start.map(|s| s.get().controls_on(&case, shift));
    let controls = controls.transpose().map_err(raise)?;
    interruptible(py, move || {
        let mut problem = SchedulingProblem::from_owned(case)?;
        // A start that cannot be simulated with the new inputs is no help.
        let simulated = controls.and_then(|c| problem.reconstruct(&c).ok().map(|s| (c, s)));
        let (schedule, bound) = match (gap, simulated) {
            (Some(gap), start) => {
                if let Some((_, schedule)) = start {
                    // Only a verified plan can start this search.
                    problem.set_schedule(&schedule, &options.time_accuracy).ok();
                }
                let result = problem.solve_with_gap(&options, gap)?;
                (result.schedule, Some(result.bound))
            }
            (None, Some((controls, _))) => (problem.solve_from(&controls, &options)?, None),
            (None, None) => (problem.solve(&options)?, None),
        };
        Ok(Solution {
            problem,
            schedule,
            bound,
        })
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
    let section = openshop::Section::circle(diameter).map_err(raise)?;
    serde_json::to_string(&section).map_err(malformed)
}

#[pymodule]
mod _native {
    #[pymodule_export]
    use super::{Solution, check, circle, simulate, solve};
}
