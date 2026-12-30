//! Optimize a JSON watercourse and write its schedule to standard output.
//! Search steps and a `solve` summary line with times in seconds go to standard error.

use straum::{Problem, ScheduleCase, SolveOptions};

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
    let options = SolveOptions {
        time_limit: seconds,
        ..Default::default()
    };
    let problem = Problem::new(&case)?;
    let solution = problem
        .search(&options)
        .progress(|event| eprintln!("{event}"))
        .run()?;
    let first = (solution.log.first_verified())
        .map_or_else(|| "none".into(), |t| format!("{:.3}", t.as_secs_f64()));
    eprintln!(
        "solve first_verified={first} elapsed={:.3} objective={}",
        solution.log.elapsed.as_secs_f64(),
        solution.schedule.objective
    );
    println!("{}", serde_json::to_string_pretty(&solution.schedule)?);
    Ok(())
}
