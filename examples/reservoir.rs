//! Construct and optimize a watercourse using the native Rust API.

use openshop::{
    Boundary, Bounds, Efficiency, HydroSystem, Plant, Reservoir, ScheduleCase, SchedulingProblem,
    SolveOptions, StorageCurve, Unit,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut unit = Unit::new(
        "Unit",
        "Station",
        Bounds::new(5., 20.),
        Bounds::new(1., 25.),
        Bounds::new(35., 105.),
        Efficiency::constant(0.9),
    );
    unit.switching.startup_cost = 100.0.into();
    let system = HydroSystem {
        reservoirs: vec![Reservoir {
            inflow: Default::default(),
            history: Default::default(),
            name: "Lake".into(),
            storage: Bounds::new(1e6, 4e6),
            initial_storage: 3e6,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 40.,
                slope: 20e-6,
                curvature: 0.,
            },
            water_value: 0.001,
        }],
        boundaries: vec![Boundary {
            name: "Sea".into(),
            head: 20.0.into(),
        }],
        plants: vec![Plant::new("Station", "Lake", "Sea")],
        units: vec![unit],
        ..Default::default()
    };
    let case = ScheduleCase::new(system, vec![0., 1., 2.], vec![-100., 150.]);
    let mut problem = SchedulingProblem::new(&case)?;
    let schedule = problem
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })?
        .schedule;
    if !schedule.validation.feasible {
        return Err("no feasible schedule found".into());
    }
    println!("Revenue: {:.2}", schedule.objective);
    for (unit, flows) in problem.case().system.units.iter().zip(&schedule.unit_flow) {
        println!("{} discharge (m³/s): {flows:?}", unit.name);
    }
    Ok(())
}
