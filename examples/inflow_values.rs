//! Price a saved schedule. Arguments are case JSON and schedule JSON.
use openshop::{Schedule, ScheduleCase, SchedulingProblem, SolveOptions};
use std::{env, error::Error, fs::File, time::Instant};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let usage = "inflow_values CASE.json SCHEDULE.json";
    let case: ScheduleCase = serde_json::from_reader(File::open(args.next().ok_or(usage)?)?)?;
    let schedule: Schedule = serde_json::from_reader(File::open(args.next().ok_or(usage)?)?)?;
    let problem = SchedulingProblem::new(&case)?;
    let start = Instant::now();
    let values = problem.inflow_values(&schedule, &SolveOptions::default())?;
    eprintln!(
        "inflow pricing {:?}, residual {}",
        start.elapsed(),
        values.stationarity_residual()
    );
    serde_json::to_writer(
        std::io::stdout(),
        &serde_json::json!({
            "stationarity_residual": values.stationarity_residual(),
            "complementarity_residual": values.complementarity_residual(),
            "prices": values.prices(),
        }),
    )?;
    Ok(())
}
