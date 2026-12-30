//! Solve from scratch or check a saved schedule against a case-wide objective bound.
use std::{env, error::Error, fs::File, time::Instant};
use straum::{Problem, Schedule, ScheduleCase, SearchLog, SolveOptions};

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
    let problem = Problem::new(&case)?;
    let mut search = problem.search(&options);
    if source != "cold" {
        let schedule: Schedule = serde_json::from_reader(File::open(source)?)?;
        let schedule = problem.verify(&schedule, &options.time_accuracy)?;
        if !schedule.is_verified() {
            return Err("the saved schedule does not keep every limit".into());
        }
        search = search.start(&schedule);
    }
    let result = search.run();
    let elapsed = start.elapsed().as_secs_f64();
    let timing = |log: &SearchLog| {
        let first = log.first_verified;
        let first = first.map_or_else(|| "none".into(), |t| format!("{:.3}s", t.as_secs_f64()));
        format!("first_verified={first} elapsed={elapsed:.3}s")
    };
    let solution = match result {
        Ok(solution) => solution,
        Err(error) => {
            if let Some(search) = error.search() {
                let upper = search.upper_bound;
                let upper = upper.map_or_else(|| "none".into(), |u| format!("{u:.2}"));
                let timing = timing(&search.log);
                println!("objective=none upper={upper} gap=none {timing}");
            }
            return Err(error.into());
        }
    };
    let timing = timing(&solution.log);
    let Some(bound) = solution.bound else {
        println!(
            "objective={:.2} on_case_steps=none upper=none gap=none {timing}",
            solution.schedule.objective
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
