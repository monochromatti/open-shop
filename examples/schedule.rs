//! Optimize a JSON watercourse and write its schedule to standard output.
//! Search steps and a `solve` summary line with times in seconds go to standard error.

use openshop::{ScheduleCase, SchedulingProblem, SolveOptions};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut arguments = std::env::args().skip(1);
    let path = arguments.next();
    let seconds = arguments
        .next()
        .map(|s| s.parse())
        .transpose()?
        .unwrap_or(10.);
    let case: ScheduleCase = if let Some(path) = path {
        serde_json::from_reader(std::fs::File::open(path)?)?
    } else {
        serde_json::from_str(include_str!("data/tabulated_cascade.json"))?
    };
    let report = SchedulingProblem::new(&case)?.solve_report(&SolveOptions {
        time_limit: seconds,
        ..Default::default()
    })?;
    for event in &report.events {
        eprintln!("{:.3}s {:?}", event.elapsed.as_secs_f64(), event.step);
    }
    let first = report
        .first_verified
        .map_or_else(|| "none".into(), |t| format!("{:.3}", t.as_secs_f64()));
    let schedule = report.schedule;
    eprintln!(
        "solve first_verified={first} elapsed={:.3} objective={}",
        report.elapsed.as_secs_f64(),
        schedule.objective
    );
    println!("{}", serde_json::to_string_pretty(&schedule)?);
    if !schedule.validation.feasible {
        return Err("no physically feasible schedule was found".into());
    }
    Ok(())
}
