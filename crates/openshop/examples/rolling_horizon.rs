//! Compare cold and warm replanning after executing a feasible schedule prefix.

use openshop::{
    Attribute, Object, OperationalSeries, Schedule, ScheduleCase, SchedulingProblem, SolveOptions,
};
use serde_json::json;
use std::{fs::File, time::Instant};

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
    let edge = case.prices.len() / 2;
    let time = case.grid[edge];
    let problem = SchedulingProblem::new(&case)?;
    let mut next = problem.restart_case(&schedule, time)?;
    match scenario.as_str() {
        "forecast" => {
            for (j, price) in next.prices.iter_mut().enumerate() {
                *price *= if j % 2 == 0 { 0.85 } else { 1.2 };
            }
        }
        "outage" => {
            let g = case
                .system
                .units
                .iter()
                .position(|unit| {
                    unit.mode == openshop::UnitMode::Generate
                        && !case.commitment.contains_key(&unit.name)
                })
                .ok_or("expected a generating unit without prescribed commitment")?;
            let unit = &case.system.units[g];
            next.operations.retain(|series| {
                series.object != Object::Unit(unit.name.clone())
                    || series.attribute != Attribute::Maintenance
            });
            next.operations.push(OperationalSeries {
                object: Object::Unit(unit.name.clone()),
                attribute: Attribute::Maintenance,
                times: vec![time],
                values: vec![1.],
            });
        }
        "restriction" => {
            let reservoir = &case.system.reservoirs[0];
            let index = schedule
                .grid
                .iter()
                .position(|&t| t == time)
                .ok_or("missing restart vertex")?;
            let ceiling = schedule.storage[0][index].max(*schedule.storage[0].last().unwrap());
            let object = Object::Reservoir(reservoir.name.clone());
            next.operations.retain(|series| {
                series.object != object || series.attribute != Attribute::StorageMax
            });
            next.operations.push(OperationalSeries {
                object,
                attribute: Attribute::StorageMax,
                times: vec![time],
                values: vec![ceiling],
            });
        }
        _ => return Err("expected forecast, outage or restriction".into()),
    }
    let mut controls = schedule.controls()?;
    for row in &mut controls.commitment {
        row.drain(..edge);
    }
    for row in controls
        .unit_flow
        .iter_mut()
        .chain(&mut controls.river_opening)
        .chain(&mut controls.tunnel_opening)
    {
        row.drain(..edge);
    }
    if let Some(reserve) = &mut controls.reserve_capacity {
        for row in reserve.up.iter_mut().chain(&mut reserve.down).flatten() {
            row.drain(..edge);
        }
    }
    if let Some(guess) = &mut controls.head_guess {
        let k = guess.grid.partition_point(|&t| t < time);
        guess.grid.drain(..k);
        for row in &mut guess.head {
            row.drain(..k);
        }
    }
    if let Some(path) = args.next() {
        serde_json::to_writer_pretty(File::create(path)?, &next)?;
    }
    let problem = SchedulingProblem::new(&next)?;
    let options = SolveOptions {
        time_limit: seconds,
        ..Default::default()
    };
    let start = Instant::now();
    let cold = problem.solve(&options);
    let cold_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let warm = problem.solve_from(&controls, &options);
    let warm_seconds = start.elapsed().as_secs_f64();
    let outcome = |schedule: Result<Schedule, openshop::Error>, elapsed| match schedule {
        Ok(schedule) => json!({
            "feasible": schedule.validation.feasible, "objective": schedule.objective, "seconds": elapsed,
        }),
        Err(error) => json!({"error": error.to_string(), "feasible": false, "seconds": elapsed}),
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
