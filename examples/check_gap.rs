//! Solve from scratch or check a saved schedule against a case-wide objective bound.
use std::{env, error::Error, fs::File, time::Instant};
use straum::{Schedule, ScheduleCase, SchedulingProblem, SolveOptions};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let usage = "check_gap CASE.json (cold|SCHEDULE.json) SECONDS [RELATIVE_GAP]";
    let case: ScheduleCase = serde_json::from_reader(File::open(args.next().ok_or(usage)?)?)?;
    let source = args.next().ok_or(usage)?;
    let seconds = args.next().ok_or(usage)?.parse()?;
    let gap = args.next().as_deref().unwrap_or("0.05").parse()?;
    if args.next().is_some() {
        return Err(usage.into());
    }
    let start = Instant::now();
    let options = SolveOptions {
        time_limit: seconds,
        max_relative_gap: Some(gap),
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(&case)?;
    if source != "cold" {
        let schedule: Schedule = serde_json::from_reader(File::open(source)?)?;
        problem.set_schedule(&schedule, &options.time_accuracy)?;
    }
    let report = problem.solve(&options)?;
    let elapsed = start.elapsed().as_secs_f64();
    let first = report
        .first_verified
        .map_or_else(|| "none".into(), |t| format!("{:.3}s", t.as_secs_f64()));
    let timing = format!("first_verified={first} elapsed={elapsed:.3}s");
    let Some(schedule) = report.schedule else {
        let upper = report
            .upper_bound
            .map_or_else(|| "none".into(), |u| format!("{u:.2}"));
        println!("objective=none upper={upper} gap=none {timing}");
        return Err("no verified schedule".into());
    };
    let Some(bound) = report.bound else {
        println!(
            "objective={:.2} on_case_steps=none upper=none gap=none {timing}",
            schedule.objective
        );
        return Err("no finite upper bound".into());
    };
    println!(
        "objective={:.2} on_case_steps={:.2} upper={:.2} gap={:.3}% {timing}",
        bound.feasible_value,
        bound.value_on_case_steps.unwrap_or(f64::NAN),
        bound.upper_bound,
        100. * bound.relative_gap
    );
    if !bound.relative_gap.is_finite() || bound.relative_gap > gap {
        return Err("verified schedule outside requested gap".into());
    }
    Ok(())
}
