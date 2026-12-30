//! Compare cold and warm replanning after executing a feasible schedule prefix.

use serde_json::json;
use std::{fs::File, time::Instant};
use straum::{
    Limit, Quantity, Schedule, ScheduleCase, SchedulingProblem, Series, SolveOptions,
    VerifiedSchedule,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let case: ScheduleCase =
        serde_json::from_reader(File::open(args.next().ok_or("expected case path")?)?)?;
    let schedule: Schedule = serde_json::from_reader(File::open(
        args.next().ok_or("expected executed schedule path")?,
    )?)?;
    let seconds = args
        .next()
        .ok_or("expected solve allowance in seconds")?
        .parse()?;
    let scenario = args.next().unwrap_or_else(|| "forecast".into());
    let edge = (case.grid.len() - 1) / 2;
    let time = case.grid[edge];
    let options = SolveOptions {
        time_limit: seconds,
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(&case)?;
    problem.set_schedule(&schedule, &options.time_accuracy)?;
    problem.advance(time)?;
    match scenario.as_str() {
        "forecast" => problem.update(|forecast| {
            let hours = &forecast.grid[..forecast.grid.len() - 1];
            let scaled = hours.iter().enumerate().map(|(j, &t)| {
                let factor = if j % 2 == 0 { 0.85 } else { 1.2 };
                factor * forecast.prices.at(t).expect("prices cover the horizon")
            });
            forecast.prices = Series::on_grid(&forecast.grid, scaled.collect());
        })?,
        "outage" => {
            let mut units = problem.case().system.units.iter();
            let unit = units
                .find(|unit| unit.mode == straum::UnitMode::Generate)
                .ok_or("expected a generating unit")?;
            let outage = Limit::new("Outage", Quantity::running(&unit.name));
            problem.update(|forecast| forecast.limits.push(outage.max(0.)))?;
        }
        "restriction" => {
            let reservoir = &problem.case().system.reservoirs[0];
            let index = schedule
                .grid
                .iter()
                .position(|&t| t == time)
                .ok_or("missing restart vertex")?;
            let ceiling = schedule.storage[0][index].max(*schedule.storage[0].last().unwrap());
            let limit = Limit::new("Ceiling", Quantity::storage(&reservoir.name)).max(ceiling);
            problem.update(|forecast| forecast.limits.push(limit))?;
        }
        _ => return Err("expected forecast, outage or restriction".into()),
    }
    if let Some(path) = args.next() {
        serde_json::to_writer_pretty(File::create(path)?, problem.case())?;
    }
    let (cold, cold_seconds) = {
        let mut cold_problem = SchedulingProblem::new(problem.case())?;
        let start = Instant::now();
        (
            cold_problem.solve(&options).map(|r| r.schedule),
            start.elapsed().as_secs_f64(),
        )
    };
    let start = Instant::now();
    let warm = problem.solve(&options).map(|r| r.schedule);
    let warm_seconds = start.elapsed().as_secs_f64();
    let outcome =
        |schedule: Result<Option<VerifiedSchedule>, straum::Error>, elapsed| match schedule {
            Ok(Some(schedule)) => json!({
                "feasible": true, "objective": schedule.objective, "seconds": elapsed,
            }),
            Ok(None) => {
                json!({"error": "no verified schedule", "feasible": false, "seconds": elapsed})
            }
            Err(error) => {
                json!({"error": error.to_string(), "feasible": false, "seconds": elapsed})
            }
        };
    println!(
        "{}",
        json!({
            "scenario": scenario, "restart_time": time,
            "cold": outcome(cold, cold_seconds), "warm": outcome(warm, warm_seconds),
        })
    );
    Ok(())
}
