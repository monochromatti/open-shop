use crate::support::*;
use straum::*;

fn cascade() -> ScheduleCase {
    serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap()
}

fn resume(problem: &SchedulingProblem<'_>) -> SchedulingProblem<'static> {
    let bytes = serde_json::to_vec(problem).unwrap();
    serde_json::from_slice(&bytes).unwrap()
}

#[test]
fn rolling_replay_resumes_with_executed_water_history_and_future_forecast() {
    let options = SolveOptions::default();
    let case = cascade();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap().schedule.unwrap();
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
    let second = restored.solve(&options).unwrap().schedule.unwrap();
    assert!(second.validation.feasible, "{:?}", second.validation);
    restored.advance(1.).unwrap();
    let third = restored.solve(&options).unwrap().schedule.unwrap();
    assert!(third.validation.feasible, "{:?}", third.validation);
    assert_eq!(third.operating_grid, vec![1., 2., 3.]);
}

#[test]
fn a_rejected_forecast_preserves_the_plan_and_an_interrupted_solve_preserves_the_new_forecast() {
    let options = SolveOptions::default();
    let system = HydroSystem {
        reservoirs: vec![Reservoir {
            storage: Bounds::new(1e6, 4e6),
            initial_storage: 3e6,
            ..lake("Lake", flat(100.))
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
    let original = problem.solve(&options).unwrap().schedule.unwrap();
    assert!(original.validation.feasible);
    assert!(problem.update(|f| f.prices = f64::NAN.into()).is_err());
    assert_eq!(problem.schedule().unwrap().objective, original.objective);

    problem.update(|case| case.prices = 200.0.into()).unwrap();
    let repriced = problem.solve(&options).unwrap().schedule.unwrap();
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
    let outcome = problem.solve(&interrupted).map(|r| r.schedule);
    let mut problem = resume(&problem);
    assert_eq!(problem.case().prices.at(0.), Some(400.));
    assert!(outcome.is_err() || !outcome.unwrap().validation.feasible);
    assert!(problem.schedule().is_none());
    let replacement = problem.solve(&options).unwrap().schedule.unwrap();
    assert!(replacement.validation.feasible);
    assert!(replacement.commitment[unit].iter().all(|&on| !on));
}

#[test]
fn a_plan_with_its_own_time_steps_can_be_solved_again() {
    // The lakes level out within hours, so the plan needs finer steps than the
    // operating grid. New input or accuracy meets the plan on those steps.
    let lake = |name: &str, elevation: f64, initial_storage: f64| Reservoir {
        storage: Bounds::new(0., 4e5),
        initial_storage,
        ..lake(name, sloping(elevation, 2e-5))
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
    let mut options = SolveOptions::default();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap().schedule.unwrap();
    assert!(first.time.node(0).len() > case.grid.len());
    problem
        .update(|c| {
            let inflow = vec![0., 0., 0., 30., 0., 0.];
            c.system.reservoirs[0].inflow = Series::on_grid(&c.grid, inflow);
        })
        .unwrap();
    assert!(
        problem
            .solve(&options)
            .unwrap()
            .schedule
            .unwrap()
            .validation
            .feasible
    );
    options.time_accuracy = TimeAccuracy {
        absolute_storage: 20.,
        relative_storage: 1e-4,
        level: 1e-3,
        relative_objective: 1e-3,
    };
    assert!(
        problem
            .solve(&options)
            .unwrap()
            .schedule
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn controls_follow_the_clock_and_the_names_of_a_later_case() {
    let first = cascade();
    let options = SolveOptions::default();
    let schedule = SchedulingProblem::new(&first)
        .unwrap()
        .solve(&options)
        .unwrap()
        .schedule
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
    again.start_from(controls).unwrap();
    let report = again.solve(&options).unwrap();
    let start = &report.events[0].step;
    assert!(matches!(start, straum::SearchStep::WarmStart(Some(trial)) if trial.verified));
    assert!(
        report.schedule.as_ref().unwrap().objective
            >= schedule.objective - 1e-6 * schedule.objective.abs()
    );
}

#[test]
fn warm_start_repairs_infeasible_inflow_and_production_changes() {
    let options = SolveOptions::default();
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3.];
    case.prices = Series::on_grid(&case.grid, vec![40., 60., 50.]);
    free_units(&mut case);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap().schedule.unwrap();
    assert!(first.validation.feasible);
    let old_power = first.net_power(&case).unwrap()[0];

    // Cap planned production in hour 0 below the previous output and change
    // inflow so verbatim replay violates the new limit, then verify warm start
    // repairs it.
    let target = old_power * 0.6;
    problem
        .update(|c| {
            c.system.reservoirs[0].inflow = 2.0.into();
            c.limits.push(
                Limit::new("Planned", Quantity::power("Station")).max(Series::on_grid(
                    &c.grid,
                    vec![target, f64::INFINITY, f64::INFINITY],
                )),
            );
        })
        .unwrap();
    let report = problem.solve(&options).unwrap();
    assert!(matches!(
        report.events[0].step,
        SearchStep::WarmStart(Some(trial)) if !trial.verified
    ));
    let repaired = report.schedule.as_ref().unwrap();
    assert!(repaired.validation.feasible);
    assert!(repaired.time_error.as_ref().unwrap().converged());
    assert!(repaired.net_power(problem.case()).unwrap()[0] <= target + 1e-3);
}

#[test]
fn update_warm_starts_across_longer_horizon_water_value_and_static_changes() {
    let options = SolveOptions::default();
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3.];
    case.prices = Series::on_grid(&case.grid, vec![40., 70., 50.]);
    free_units(&mut case);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    assert!(
        problem
            .solve(&options)
            .unwrap()
            .schedule
            .unwrap()
            .validation
            .feasible
    );

    // Extend the horizon, change end water value and static turbine/reservoir data.
    problem
        .update(|c| {
            c.grid = vec![0., 1., 2., 3., 4., 5., 6.];
            c.prices = Series::on_grid(&c.grid, vec![40., 70., 50., 80., 35., 60.]);
            c.system.reservoirs[0].water_value = 0.004;
            c.system.reservoirs[0].level = sloping(42., 18e-6);
            c.system.units[0].efficiency = Efficiency::constant(0.85);
        })
        .unwrap();
    let report = problem.solve(&options).unwrap();
    assert!(matches!(
        report.events[0].step,
        SearchStep::WarmStart(Some(_))
    ));
    let updated = report.schedule.as_ref().unwrap();
    assert!(updated.validation.feasible);
    assert!(updated.time_error.as_ref().unwrap().converged());
    assert_eq!(updated.operating_grid, vec![0., 1., 2., 3., 4., 5., 6.]);
}

#[test]
fn controls_for_case_handles_added_objects_and_adapts_gate_positions() {
    let options = SolveOptions::default();
    let mut first = reservoir_case();
    first.grid = vec![0., 1., 2.];
    first.prices = Series::on_grid(&first.grid, vec![50., 60.]);
    free_units(&mut first);
    first.system.reservoirs.push(Reservoir {
        water_value: 0.01,
        ..lake("Lower", sloping(95., 1e-5))
    });
    first.system.tunnels.push(Tunnel {
        gate: Some(Gate::positions(vec![1.])),
        ..Tunnel::new("Link", "Lake", "Lower", 40., Element::loss(0.01))
    });
    let schedule = SchedulingProblem::new(&first)
        .unwrap()
        .solve(&options)
        .unwrap()
        .schedule
        .unwrap();
    let controls = schedule.controls().unwrap();
    assert_eq!(controls.tunnel_opening[0], vec![1., 1.]);

    // Longer horizon, restricted gate position, and an added unit.
    let mut next = first.clone();
    next.grid = vec![0., 1., 2., 3., 4.];
    next.prices = Series::on_grid(&next.grid, vec![50., 60., 70., 40.]);
    next.system.tunnels[0].gate = Some(Gate::positions(vec![0.]));
    let mut extra = next.system.units[0].clone();
    extra.name = "Unit2".into();
    next.system.units.push(extra);

    let mapped = controls.for_case(&first, &next, 0.).unwrap();
    assert_eq!(mapped.commitment.len(), 2);
    assert_eq!(mapped.commitment[1], vec![false; 4]);
    assert!(mapped.tunnel_opening[0].iter().any(|&a| a > 0.5));
    let mut problem = SchedulingProblem::new(&next).unwrap();
    problem.start_from(mapped).unwrap();
    let report = problem.solve(&options).unwrap();
    assert!(matches!(
        report.events[0].step,
        SearchStep::WarmStart(Some(_))
    ));
    let adapted = report.schedule.as_ref().unwrap();
    assert!(adapted.validation.feasible);
    assert!(adapted.time_error.as_ref().unwrap().converged());

    // Shifted non-dyadic grids (20-minute steps) align without off-by-one drift.
    let mut third_a = reservoir_case();
    third_a.grid = vec![0., 1. / 3., 2. / 3., 1., 4. / 3.];
    third_a.prices = Series::on_grid(&third_a.grid, vec![40.; 4]);
    let mut third_b = third_a.clone();
    third_b.grid = vec![0., 1. / 3., 2. / 3., 1.];
    third_b.prices = Series::on_grid(&third_b.grid, vec![40.; 3]);
    let sample = Controls {
        commitment: vec![vec![true; 4]],
        unit_flow: vec![vec![6., 8., 10., 12.]],
        ..Default::default()
    };
    let shifted = sample.for_case(&third_a, &third_b, -1. / 3.).unwrap();
    assert_eq!(shifted.unit_flow[0], vec![8., 10., 12.]);

    // Non-finite shift and unrelated watercourses are rejected.
    assert!(controls.for_case(&first, &next, f64::NAN).is_err());
    let mut unrelated = reservoir_case();
    unrelated.system.units[0].name = "OtherUnit".into();
    assert!(controls.for_case(&first, &unrelated, 0.).is_err());
}
