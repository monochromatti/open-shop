//! Compare cold and warm replanning after executing a feasible schedule prefix.

use serde_json::json;
use std::{fs::File, time::Instant};
use straum::{
    Limit, Problem, Quantity, Schedule, ScheduleCase, SearchBuilder, Series, SolveOptions, Start,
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
    let problem = Problem::new(&case)?;
    let mut forecast = problem.restart_case(&schedule, time)?;
    match scenario.as_str() {
        "forecast" => {
            let hours = &forecast.grid[..forecast.grid.len() - 1];
            let scaled = hours.iter().enumerate().map(|(j, &t)| {
                let factor = if j % 2 == 0 { 0.85 } else { 1.2 };
                factor * forecast.prices.at(t).expect("prices cover the horizon")
            });
            forecast.prices = Series::on_grid(&forecast.grid, scaled.collect());
        }
        "outage" => {
            let mut units = forecast.system.units.iter();
            let unit = units
                .find(|unit| unit.mode == straum::UnitMode::Generate)
                .ok_or("expected a generating unit")?;
            let outage = Limit::new("Outage", Quantity::running(&unit.name));
            forecast.limits.push(outage.max(0.));
        }
        "restriction" => {
            let reservoir = &forecast.system.reservoirs[0];
            let index = schedule
                .grid
                .iter()
                .position(|&t| t == time)
                .ok_or("missing restart vertex")?;
            let ceiling = schedule.storage[0][index].max(*schedule.storage[0].last().unwrap());
            let limit = Limit::new("Ceiling", Quantity::storage(&reservoir.name)).max(ceiling);
            forecast.limits.push(limit);
        }
        _ => return Err("expected forecast, outage or restriction".into()),
    }
    if let Some(path) = args.next() {
        serde_json::to_writer_pretty(File::create(path)?, &forecast)?;
    }
    let start = Start::try_from(&schedule)?.for_case(&case, &forecast, 0.)?;
    let next = Problem::new(&forecast)?;
    let timed = |search: SearchBuilder<'_>| {
        let begun = Instant::now();
        let result = search.run();
        let seconds = begun.elapsed().as_secs_f64();
        match result {
            Ok(solution) => json!({
                "feasible": true, "objective": solution.schedule.objective, "seconds": seconds,
            }),
            Err(error) => {
                json!({"error": error.to_string(), "feasible": false, "seconds": seconds})
            }
        }
    };
    let cold = timed(next.search(&options));
    let warm = timed(next.search(&options).start(start));
    println!(
        "{}",
        json!({"scenario": scenario, "restart_time": time, "cold": cold, "warm": warm})
    );
    Ok(())
}
