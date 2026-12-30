use crate::support::*;
use straum::*;

fn cascade() -> ScheduleCase {
    serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap()
}

/// The case that remains after `time`, and a start from the rest of the schedule.
fn advance(problem: &Problem<'_>, schedule: &Schedule, time: f64) -> (ScheduleCase, Start) {
    let next = problem.restart_case(schedule, time).unwrap();
    let start = Start::try_from(schedule).unwrap();
    let start = start.for_case(problem.case(), &next, 0.).unwrap();
    (next, start)
}

#[test]
fn a_rolling_horizon_carries_executed_water_and_the_remaining_decisions() {
    let options = SolveOptions::default();
    let case = cascade();
    let problem = Problem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap().schedule;
    let (mut finer, _) = problem
        .validate_replay(&first, &options.time_accuracy)
        .unwrap();
    let verified = problem.verify(&finer, &options.time_accuracy).unwrap();
    assert!(verified.is_verified());
    let row = finer.unit_flow.iter_mut().find(|row| row[0] > 0.).unwrap();
    let shift = row[0] / 8.;
    row[0] += shift;
    row[1] -= shift;
    // Equal total release cannot substitute for held controls on this interval.
    let shifted = problem.verify(&finer, &options.time_accuracy).unwrap();
    assert!(!shifted.is_verified(), "{:?}", problem.violations(&shifted));

    let time = 0.5;
    let index = first.grid.iter().position(|&t| t == time).unwrap();
    let storage: Vec<_> = first.storage.iter().map(|row| row[index]).collect();
    let (mut next, start) = advance(&problem, &first, time);
    assert_eq!(next.grid[0], time);
    for (r, volume) in next.system.reservoirs.iter().zip(storage) {
        assert!((r.initial_storage - volume).abs() < 1e-6);
    }
    assert!(next.system.rivers.iter().any(|river| {
        river.history.times.last() == Some(&time)
            && river.history.values.iter().flatten().any(|&q| q > 0.)
    }));
    // The rest of the first schedule keeps its decisions and time steps.
    let steps = start.time.as_ref().unwrap();
    assert!(steps.node(0).len() < first.time.node(0).len());
    for (row, old) in start.controls.unit_flow.iter().zip(&first.unit_flow) {
        assert_eq!(row.len(), next.grid.len() - 1);
        assert!(old.ends_with(row) || first.time.node(0) != first.operating_grid);
    }

    // A plan and its case can be stored between runs.
    next.prices = 80.0.into();
    let saved = serde_json::to_vec(&(&next, &start)).unwrap();
    let (next, start): (ScheduleCase, Start) = serde_json::from_slice(&saved).unwrap();
    let problem = Problem::new(&next).unwrap();
    let second = problem.search(&options).start(start).run().unwrap();
    let warm = second.log.events[0].result.as_ref().unwrap();
    assert!(warm.verified, "{:?}", second.log.events[0]);
    let (last, start) = advance(&problem, &second.schedule, 1.);
    let problem = Problem::new(&last).unwrap();
    let third = problem.search(&options).start(start).run().unwrap();
    assert_eq!(third.schedule.operating_grid, vec![1., 2., 3.]);
}

#[test]
fn new_prices_and_outages_replace_the_decisions_of_the_start() {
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
    let mut case = ScheduleCase::new(system, vec![0., 1., 2.], vec![100., 100.]);
    let original = Problem::new(&case).unwrap().solve(&options).unwrap();
    let original = original.schedule;

    case.prices = 200.0.into();
    let problem = Problem::new(&case).unwrap();
    let repriced = problem.search(&options).start(&original).run().unwrap();
    assert!((repriced.schedule.objective - 2. * original.objective).abs() < 1e-6);

    assert!(original.commitment[0][0]);
    case.prices = Series::steps(vec![0., 1.], vec![400., 200.]);
    case.limits
        .push(Limit::new("Maintenance", Quantity::running("Unit")).max(0.));
    let problem = Problem::new(&case).unwrap();
    let replaced = problem.search(&options).start(&original).run().unwrap();
    assert!(replaced.schedule.commitment[0].iter().all(|&on| !on));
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
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake("A", 105., 1e5), lake("B", 100., 2e5)],
            tunnels: vec![Tunnel::new("Link", "A", "B", 60., Element::loss(0.002))],
            ..Default::default()
        },
        (0..=6).map(f64::from).collect(),
        vec![0.; 6],
    );
    let mut options = SolveOptions::default();
    let first = Problem::new(&case).unwrap().solve(&options).unwrap();
    let first = first.schedule;
    assert!(first.time.node(0).len() > case.grid.len());
    let inflow = vec![0., 0., 0., 30., 0., 0.];
    case.system.reservoirs[0].inflow = Series::on_grid(&case.grid, inflow);
    let problem = Problem::new(&case).unwrap();
    let second = problem.search(&options).start(&first).run().unwrap();
    options.time_accuracy = TimeAccuracy {
        absolute_storage: 20.,
        relative_storage: 1e-4,
        level: 1e-3,
        relative_objective: 1e-3,
    };
    let start = &second.schedule;
    assert!(problem.search(&options).start(start).run().is_ok());
}

#[test]
fn controls_follow_the_clock_and_the_names_of_a_later_case() {
    let first = cascade();
    let options = SolveOptions::default();
    let schedule = Problem::new(&first)
        .unwrap()
        .solve(&options)
        .unwrap()
        .schedule;
    // The clock of the later case starts at hour 1, and it lists units in reverse.
    let mut later = first.clone();
    later.grid = vec![0., 1., 2., 3.];
    later.system.units.reverse();
    let controls = schedule.controls().unwrap();
    let moved = controls.for_case(&first, &later, -1.).unwrap();
    for (row, old) in moved.unit_flow.iter().rev().zip(&controls.unit_flow) {
        assert_eq!(row[..], [old[2], old[3], old[3]]);
    }
    let again = Problem::new(&first).unwrap();
    let solution = again.search(&options).start(controls).run().unwrap();
    let start = &solution.log.events[0];
    assert_eq!(start.step, SearchStep::WarmStart);
    assert!(start.result.as_ref().unwrap().verified);
    assert!(solution.schedule.objective >= schedule.objective - 1e-6 * schedule.objective.abs());
}

#[test]
fn warm_start_repairs_infeasible_inflow_and_production_changes() {
    let options = SolveOptions::default();
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3.];
    case.prices = Series::on_grid(&case.grid, vec![40., 60., 50.]);
    free_units(&mut case);
    let problem = Problem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap().schedule;
    let old_power = first.net_power(&case).unwrap()[0];

    // Cap planned production in hour 0 below the previous output and change
    // inflow so verbatim replay violates the new limit, then verify warm start
    // repairs it.
    let target = old_power * 0.6;
    case.system.reservoirs[0].inflow = 2.0.into();
    let most = Series::on_grid(&case.grid, vec![target, f64::INFINITY, f64::INFINITY]);
    case.limits
        .push(Limit::new("Planned", Quantity::power("Station")).max(most));
    let problem = Problem::new(&case).unwrap();
    let solution = problem.search(&options).start(&first).run().unwrap();
    let start = solution.log.events[0].result.as_ref().unwrap();
    assert!(!start.verified);
    assert_eq!(start.worst.as_ref().unwrap().name, "Planned");
    let repaired = solution.schedule;
    assert!(repaired.net_power(problem.case()).unwrap()[0] <= target + 1e-3);
}

#[test]
fn a_start_maps_to_a_longer_horizon_with_other_water_values_and_machines() {
    let options = SolveOptions::default();
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3.];
    case.prices = Series::on_grid(&case.grid, vec![40., 70., 50.]);
    free_units(&mut case);
    let problem = Problem::new(&case).unwrap();
    let first = problem.solve(&options).unwrap().schedule;

    // Extend the horizon, change end water value and static turbine/reservoir data.
    let mut longer = case.clone();
    longer.grid = vec![0., 1., 2., 3., 4., 5., 6.];
    longer.prices = Series::on_grid(&longer.grid, vec![40., 70., 50., 80., 35., 60.]);
    longer.system.reservoirs[0].water_value = 0.004;
    longer.system.reservoirs[0].level = sloping(42., 18e-6);
    longer.system.units[0].efficiency = Efficiency::constant(0.85);
    let start = Start::try_from(&first).unwrap();
    let start = start.for_case(&case, &longer, 0.).unwrap();
    assert!(start.time.is_none());
    let problem = Problem::new(&longer).unwrap();
    let solution = problem.search(&options).start(start).run().unwrap();
    assert!(solution.log.events[0].result.is_ok());
    let updated = solution.schedule;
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
    let schedule = Problem::new(&first)
        .unwrap()
        .solve(&options)
        .unwrap()
        .schedule;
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
    let problem = Problem::new(&next).unwrap();
    let solution = problem.search(&options).start(mapped).run().unwrap();
    assert!(solution.log.events[0].result.is_ok());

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
