//! Solve from scratch or check a saved schedule against a case-wide objective bound.
use openshop::{BoundedOutcome, Schedule, ScheduleCase, SchedulingProblem, SolveOptions};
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
    let report = problem.bounded_report(&options, gap)?;
    let elapsed = start.elapsed().as_secs_f64();
    let first = report
        .timings
        .first_verified
        .map_or_else(|| "none".into(), |t| format!("{:.3}s", t.as_secs_f64()));
    let timing = format!(
        "first_verified={first} bounding={:.3}s water_planning={:.3}s reconstruction={:.3}s replay={:.3}s dispatch={:.3}s search={:.3}s elapsed={elapsed:.3}s",
        report.timings.bounding.as_secs_f64(),
        report.timings.water_planning.as_secs_f64(),
        report.timings.reconstruction.as_secs_f64(),
        report.timings.replay.as_secs_f64(),
        report.timings.dispatch.as_secs_f64(),
        report.timings.elapsed.as_secs_f64()
    );
    match report.outcome {
        BoundedOutcome::Verified(result) => {
            let bound = result.bound;
            println!(
                "objective={:.2} upper={:.2} gap={:.3}% {timing}",
                bound.feasible_value,
                bound.upper_bound,
                100. * bound.relative_gap
            );
            if !bound.relative_gap.is_finite() || bound.relative_gap > gap {
                return Err("verified schedule outside requested gap".into());
            }
        }
        BoundedOutcome::Unverified {
            upper_bound,
            controls_available,
            ..
        } => {
            println!(
                "objective=none upper={upper_bound:.2} gap=none controls_available={controls_available} {timing}"
            );
            return Err("no verified schedule".into());
        }
    }
    Ok(())
}
