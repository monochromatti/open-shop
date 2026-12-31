//! The search over unit states, and what it returns when its bound is too loose.
use crate::support::*;
use straum::*;

#[test]
fn weekly_cold_start_preserves_a_short_price_peak_on_replay() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = (0..=168).map(f64::from).collect();
    case.prices = Series::steps(vec![0., 81., 82.], vec![-100., 150., -100.]);
    let options = SolveOptions::default();
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.solve(&options).unwrap().schedule;
    let fine = replay_finer(&problem, &schedule);
    assert!(fine.objective > 0.);
    assert!(schedule.unit_flow[0][81] >= 5.);
    assert!(schedule.unit_flow[0][80].abs() < 1e-7);
}

#[test]
fn full_grid_recovers_one_profitable_hour_with_limited_water() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = (0..=120).map(f64::from).collect();
    case.prices = Series::steps(vec![0., 2.], vec![100., -100.]);
    // Either profitable hour works, but even minimum discharge for both
    // would require 36,000 m³.
    let lake = &mut case.system.reservoirs[0];
    lake.initial_storage = lake.storage.min + 19_000.;
    lake.water_value = 0.;
    lake.level = flat(120.);
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let result = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-5),
            ..options.clone()
        })
        .unwrap()
        .reached(1e-5);
    assert_eq!(result.bound.scope, BoundScope::Case);
    assert!(result.bound.gap.unwrap().relative <= 1e-5);
    let optimum = 100. * 0.00981 * 100. * 0.9 * 19_000. / 3600.;
    assert!((result.schedule.objective - optimum).abs() < 1e-4);
    assert_eq!(
        result.schedule.commitment[0][..2]
            .iter()
            .filter(|&&on| on)
            .count(),
        1
    );
    replay_finer(&problem, &result.schedule);
}

#[test]
fn a_schedule_outside_the_requested_gap_is_returned_with_its_bound() {
    // Drawdown lowers the income of later hours. The energy bound approaches
    // this nonlinear loss but does not reach it.
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3.];
    case.prices = Series::on_grid(&case.grid, vec![90., 120., 100.]);
    free_units(&mut case);
    case.system.reservoirs[0].initial_storage = 1.1e6;
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    for gap in [f64::NAN, -1., f64::INFINITY] {
        assert!(matches!(
            problem.solve(&SolveOptions {
                max_relative_gap: Some(gap),
                ..options.clone()
            }),
            Err(SolveError::Input(_))
        ));
    }
    let solution = problem.solve(&with_gap(0.)).unwrap();
    assert!(
        solution
            .bound
            .expect("a finite bound")
            .gap
            .unwrap()
            .relative
            > 0.
    );
    replay_finer(&problem, &solution.schedule);
    problem.solve(&with_gap(1e-5)).unwrap().reached(1e-5);
    let no_time = SolveOptions {
        time_limit: 0.,
        ..with_gap(0.05)
    };
    assert!(matches!(problem.solve(&no_time), Err(SolveError::Input(_))));
}

#[test]
fn flat_prices_do_not_hide_a_one_hour_inflow_that_would_otherwise_spill() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = (0..=120).map(f64::from).collect();
    case.prices = Series::on_grid(&case.grid, vec![100.; 120]);
    let lake = &mut case.system.reservoirs[0];
    lake.storage.max = lake.storage.min + 10_000.;
    lake.initial_storage = lake.storage.min;
    lake.level = flat(120.);
    lake.water_value = 0.;
    // Storage cannot hold even one hour of minimum turbine discharge.
    // Only the inflow hour can generate, regardless of the switching grid.
    lake.inflow = Series::steps(vec![0., 1., 2.], vec![0., 6., 0.]);
    case.system.rivers.push(River {
        transport: RiverTransport::Fixed { delay: 1. },
        history: History::steps(vec![-1., 0.], vec![0.]),
        ..river("Spill", "Lake", "Sea", 10.)
    });
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let schedule = problem.solve(&options).unwrap().schedule;
    let fine = replay_finer(&problem, &schedule);
    assert!((fine.objective - 529.74).abs() < 1e-4);
    assert!(schedule.commitment[0][1]);
    assert!(fine.river_release[0].iter().all(|q| q.abs() < 1e-6));
}

#[test]
fn bounded_reports_enclose_the_optimum_of_a_water_limited_unit() {
    // Constant head, no terminal reward. At 19,800 m³ we can run a single
    // hour at 5.5 m³/s, but not two hours at the minimum (5 m³/s).
    // Include a compulsory run to exercise negative and zero optimal values.
    for (prices, compulsory) in [
        ([90., 120., 100.], false),
        ([50., -30., 50.], false),
        ([-10., -20., -30.], false),
        ([0., 0., 0.], true),
        ([-25., -10., -20.], true),
    ] {
        let mut case = reservoir_case();
        case.grid = vec![0., 1., 2., 3.];
        case.prices = Series::on_grid(&case.grid, prices.to_vec());
        free_units(&mut case);
        if compulsory {
            prescribe(&mut case, "Unit", vec![true, false, false]);
        }
        let lake = &mut case.system.reservoirs[0];
        lake.initial_storage = lake.storage.min + 19_800.;
        lake.water_value = 0.;
        lake.level = flat(120.);
        let optimum = 0.00981
            * 100.
            * 0.9
            * if compulsory {
                5. * prices[0]
            } else {
                5.5 * prices.into_iter().fold(0., f64::max)
            };
        let problem = Problem::new(&case).unwrap();
        let report = problem.solve(&with_gap(1e-5)).unwrap();
        let bound = report.bound.as_ref().expect("a finite bound");
        assert!(
            bound.feasible_value <= optimum + 1e-6 && optimum <= bound.upper_bound + 1e-6,
            "{optimum} {bound:?}"
        );
        assert!(bound.gap.unwrap().relative <= 1e-5);
        assert!(report.log.first_verified().unwrap() <= report.log.elapsed);
    }
}

#[test]
fn a_search_without_time_is_inconclusive() {
    let case = reservoir_case();
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions {
        time_limit: 1e-9,
        ..with_gap(1e-5)
    };
    let error = problem.solve(&options).unwrap_err();
    let SolveError::NoSolution(search) = &error else {
        panic!("{error}")
    };
    assert!(search.out_of_time);
    assert!(search.nearest.is_none() && search.upper_bound.is_none());
    assert!(error.to_string().contains("all of the time allowed"));
}
