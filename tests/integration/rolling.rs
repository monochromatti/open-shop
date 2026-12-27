use openshop::{
    Boundary, Bounds, Efficiency, Element, HydroSystem, Limit, Plant, Quantity, Reservoir,
    ScheduleCase, SchedulingProblem, Series, SolveOptions, StorageCurve, TimeAccuracy, Tunnel,
    Unit,
};

fn cascade() -> ScheduleCase {
    serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap()
}

fn resume(problem: &SchedulingProblem<'_>) -> SchedulingProblem<'static> {
    let bytes = serde_json::to_vec(problem).unwrap();
    serde_json::from_slice(&bytes).unwrap()
}

#[test]
fn rolling_replay_resumes_with_executed_water_history_and_future_forecast() {
    let options = SolveOptions {
        time_limit: 8.,
        ..Default::default()
    };
    let case = cascade();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap();
    assert!(first.validation.feasible, "{:?}", first.validation);
    let (mut finer, _) = problem
        .validate_replay(&first, &options.time_accuracy)
        .unwrap();
    let mut imported = SchedulingProblem::new(&case).unwrap();
    imported
        .set_schedule(&finer, &options.time_accuracy)
        .unwrap();
    let objective = imported.schedule().unwrap().objective;
    let row = finer.unit_flow.iter_mut().find(|row| row[0] > 0.).unwrap();
    let shift = row[0] / 8.;
    row[0] += shift;
    row[1] -= shift;
    // Equal total release cannot substitute for held controls on this interval.
    assert!(
        imported
            .set_schedule(&finer, &options.time_accuracy)
            .is_err()
    );
    assert_eq!(imported.schedule().unwrap().objective, objective);

    let mut restored = resume(&problem);
    let schedule = restored.schedule().unwrap();
    assert!((schedule.objective - first.objective).abs() < 1e-5);
    assert!(schedule.time_error.as_ref().unwrap().converged());

    let time = 0.5;
    let index = schedule.grid.iter().position(|&t| t == time).unwrap();
    let storage: Vec<_> = schedule.storage.iter().map(|row| row[index]).collect();
    restored.advance(time).unwrap();
    assert!(restored.schedule().is_none());
    assert_eq!(restored.case().grid[0], time);
    for (r, volume) in restored.case().system.reservoirs.iter().zip(storage) {
        assert!((r.initial_storage - volume).abs() < 1e-6);
    }
    assert!(restored.case().system.rivers.iter().any(|river| {
        river.history.times.last() == Some(&time)
            && river.history.values.iter().flatten().any(|&q| q > 0.)
    }));

    restored
        .update(|forecast| forecast.prices = 80.0.into())
        .unwrap();
    let mut restored = resume(&restored);
    assert!(restored.schedule().is_none());
    assert!(restored.advance(1.).is_err());
    assert_eq!(restored.case().prices, 80.0.into());
    let second = restored.solve(&options).unwrap();
    assert!(second.validation.feasible, "{:?}", second.validation);
    restored.advance(1.).unwrap();
    let third = restored.solve(&options).unwrap();
    assert!(third.validation.feasible, "{:?}", third.validation);
    assert_eq!(third.operating_grid, vec![1., 2., 3.]);
}

#[test]
fn a_rejected_forecast_preserves_the_plan_and_an_interrupted_solve_preserves_the_new_forecast() {
    let options = SolveOptions {
        time_limit: 8.,
        ..Default::default()
    };
    let system = HydroSystem {
        reservoirs: vec![Reservoir {
            inflow: Default::default(),
            name: "Lake".into(),
            storage: Bounds::new(1e6, 4e6),
            initial_storage: 3e6,
            history: Default::default(),
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 100.,
                slope: 0.,
                curvature: 0.,
            },
            water_value: 0.,
        }],
        boundaries: vec![Boundary {
            name: "Tailwater".into(),
            head: 20.0.into(),
        }],
        plants: vec![Plant::new("Station", "Lake", "Tailwater")],
        units: vec![Unit::new(
            "Unit",
            "Station",
            Bounds::new(2., 10.),
            Bounds::new(1., 10.),
            Bounds::new(60., 100.),
            Efficiency::constant(0.9),
        )],
        ..Default::default()
    };
    let case = ScheduleCase::new(system, vec![0., 1., 2.], vec![100., 100.]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let original = problem.solve(&options).unwrap();
    assert!(original.validation.feasible);
    assert!(problem.update(|f| f.prices = f64::NAN.into()).is_err());
    assert_eq!(problem.schedule().unwrap().objective, original.objective);

    problem.update(|case| case.prices = 200.0.into()).unwrap();
    let repriced = problem.solve(&options).unwrap();
    assert!(repriced.validation.feasible);
    assert!((repriced.objective - 2. * original.objective).abs() < 1e-6);

    let unit = original.commitment.iter().position(|row| row[0]).unwrap();
    let name = problem.case().system.units[unit].name.clone();
    problem
        .update(|f| {
            f.prices = Series::steps(vec![0., 1.], vec![400., 200.]);
            f.limits
                .push(Limit::new("Maintenance", Quantity::running(name)).max(0.));
        })
        .unwrap();
    // Too short for any search step on any machine.
    let interrupted = SolveOptions {
        time_limit: 1e-9,
        ..options.clone()
    };
    let outcome = problem.solve(&interrupted);
    let mut problem = resume(&problem);
    assert_eq!(problem.case().prices.at(0.), Some(400.));
    assert!(outcome.is_err() || !outcome.unwrap().validation.feasible);
    assert!(problem.schedule().is_none());
    let replacement = problem.solve(&options).unwrap();
    assert!(replacement.validation.feasible);
    assert!(replacement.commitment[unit].iter().all(|&on| !on));
}

#[test]
fn a_plan_with_its_own_time_steps_can_be_solved_again() {
    // The lakes level out within hours, so the plan needs finer steps than the
    // operating grid. New input or accuracy meets the plan on those steps.
    let lake = |name: &str, elevation: f64, initial_storage: f64| Reservoir {
        name: name.into(),
        storage: Bounds::new(0., 4e5),
        initial_storage,
        level: StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation,
            slope: 2e-5,
            curvature: 0.,
        },
        inflow: Default::default(),
        water_value: 0.,
        history: Default::default(),
    };
    let case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake("A", 105., 1e5), lake("B", 100., 2e5)],
            tunnels: vec![Tunnel::new("Link", "A", "B", 60., Element::loss(0.002))],
            ..Default::default()
        },
        (0..=6).map(f64::from).collect(),
        vec![0.; 6],
    );
    let mut options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap();
    assert!(first.time.node(0).len() > case.grid.len());
    problem
        .update(|c| {
            let inflow = vec![0., 0., 0., 30., 0., 0.];
            c.system.reservoirs[0].inflow = Series::on_grid(&c.grid, inflow);
        })
        .unwrap();
    assert!(problem.solve(&options).unwrap().validation.feasible);
    options.time_accuracy = TimeAccuracy {
        absolute_storage: 20.,
        relative_storage: 1e-4,
        level: 1e-3,
        relative_objective: 1e-3,
    };
    assert!(problem.solve(&options).unwrap().validation.feasible);
}

#[test]
fn controls_follow_the_clock_and_the_names_of_a_later_case() {
    let first = cascade();
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let schedule = SchedulingProblem::new(&first)
        .unwrap()
        .solve(&options)
        .unwrap();
    // The clock of the later case starts at hour 1, and it lists units in reverse.
    let mut later = first.clone();
    later.grid = vec![0., 1., 2., 3.];
    later.system.units.reverse();
    let controls = schedule.controls().unwrap();
    let moved = controls.for_case(&first, &later, -1.).unwrap();
    for (row, old) in moved.unit_flow.iter().rev().zip(&controls.unit_flow) {
        assert_eq!(row[..], [old[2], old[3], old[3]]);
    }
    let mut again = SchedulingProblem::new(&first).unwrap();
    again.start_from(controls);
    let report = again.solve_report(&options).unwrap();
    let start = &report.events[0].step;
    assert!(matches!(start, openshop::SearchStep::WarmStart(Some(trial)) if trial.verified));
    assert!(report.schedule.objective >= schedule.objective - 1e-6 * schedule.objective.abs());
}
