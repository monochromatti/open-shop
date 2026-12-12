//! Solve from scratch or check a saved schedule against a case-wide objective bound.
use openshop::{Schedule, ScheduleCase, SchedulingProblem, SolveOptions};
use std::{env, error::Error, fs::File, time::Instant};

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
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(&case)?;
    if source != "cold" {
        let schedule: Schedule = serde_json::from_reader(File::open(source)?)?;
        problem.set_schedule(&schedule, &options.time_accuracy)?;
    }
    let result = problem.solve_with_gap(&options, gap)?;
    let bound = result.bound;
    println!(
        "objective={:.2} upper={:.2} gap={:.3}% elapsed={:.2}s",
        bound.feasible_value,
        bound.upper_bound,
        100. * bound.relative_gap,
        start.elapsed().as_secs_f64()
    );
    Ok(())
}
