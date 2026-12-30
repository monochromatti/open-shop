//! Record the problems that one case passes to the solvers, for
//! `scripts/compare_problems.py`.

use serde::de::DeserializeOwned;
use std::{env, error::Error, fs, path::Path};
use straum::{
    ScheduleCase, SchedulingProblem, SolveOptions,
    record::{self, Record},
};

const USAGE: &str = "record controls CASE.json SECONDS > CONTROLS.json
record problems CASE.json SECONDS FOLDER [CONTROLS.json]";

fn read<T: DeserializeOwned>(path: &str) -> Result<T, Box<dyn Error>> {
    Ok(serde_json::from_str(&fs::read_to_string(path)?)?)
}

fn main() -> Result<(), Box<dyn Error>> {
    let arguments: Vec<_> = env::args().skip(1).collect();
    let arguments: Vec<_> = arguments.iter().map(String::as_str).collect();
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
            let case: ScheduleCase = read(case)?;
            let save = |records: Vec<Record>| -> std::io::Result<()> {
                for record in records {
                    let path = Path::new(folder).join(record.name + ".txt");
                    fs::create_dir_all(path.parent().unwrap())?;
                    fs::write(path, record.text)?;
                }
                Ok(())
            };
            save(record::linear_programs(&case)?)?;
            if let Some(path) = controls.first() {
                let controls = read(path)?;
                save(record::dispatches(&case, &controls, seconds.parse()?)?)?;
            }
        }
        _ => return Err(USAGE.into()),
    }
    Ok(())
}
