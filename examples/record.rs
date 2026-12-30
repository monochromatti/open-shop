//! Record the problems that one case passes to the solvers, for
//! `scripts/compare_problems.py`.

use std::{env, error::Error, fs, path::Path};
use straum::{Controls, ScheduleCase, SchedulingProblem, SolveOptions, record};

const USAGE: &str = "record controls CASE.json SECONDS > CONTROLS.json
record problems CASE.json SECONDS FOLDER [CONTROLS.json]";

fn main() -> Result<(), Box<dyn Error>> {
    let arguments: Vec<_> = env::args().skip(1).collect();
    let arguments: Vec<_> = arguments.iter().map(String::as_str).collect();
    let read = |path: &str| -> Result<ScheduleCase, Box<dyn Error>> {
        Ok(serde_json::from_str(&fs::read_to_string(path)?)?)
    };
    match arguments[..] {
        // Controls near the optimum, to dispatch in every revision.
        ["controls", case, seconds] => {
            let report = SchedulingProblem::from_owned(read(case)?)?.solve(&SolveOptions {
                time_limit: seconds.parse()?,
                max_relative_gap: Some(0.05),
                ..Default::default()
            })?;
            let schedule = report.schedule.ok_or("no verified schedule")?;
            println!("{}", serde_json::to_string(&schedule.controls()?)?);
        }
        ["problems", case, seconds, folder, ref controls @ ..] if controls.len() < 2 => {
            let case = read(case)?;
            let mut records = record::first_linear_program(&case)?;
            if let Some(path) = controls.first() {
                let controls: Controls = serde_json::from_str(&fs::read_to_string(path)?)?;
                records.extend(record::dispatches(&case, &controls, seconds.parse()?)?);
            }
            for record in records {
                let path = Path::new(folder).join(record.name + ".txt");
                fs::create_dir_all(path.parent().unwrap())?;
                fs::write(path, record.text)?;
            }
        }
        _ => return Err(USAGE.into()),
    }
    Ok(())
}
