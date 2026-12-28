//! The search over unit states, and what it saves when its bound is too loose.
use crate::support::*;
use straum::*;

#[test]
fn weekly_cold_start_preserves_a_short_price_peak_on_replay() {
    let mut case = reservoir_case();
    free_units(&mut case);
    case.grid = (0..=168).map(f64::from).collect();
    case.prices = Series::steps(vec![0., 81., 82.], vec![-100., 150., -100.]);
    let options = SolveOptions::default();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.solve(&options).unwrap().schedule.unwrap();
    assert!(schedule.validation.feasible);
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
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    let result = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-5),
            ..options.clone()
        })
        .unwrap()
        .reached(1e-5);
    assert_eq!(result.bound.scope, BoundScope::Case);
    assert!(result.bound.relative_gap <= 1e-5);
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
    assert_eq!(
        problem.schedule().unwrap().objective,
        result.schedule.objective
    );
}

#[test]
fn unmet_case_gap_does_not_install_an_uncertified_plan() {
    // Drawdown lowers the income of later hours. The energy bound approaches
    // this nonlinear loss but does not reach it.
    let mut case = reservoir_case();
    case.grid = vec![0., 1., 2., 3.];
    case.prices = Series::on_grid(&case.grid, vec![90., 120., 100.]);
    free_units(&mut case);
    case.system.reservoirs[0].initial_storage = 1.1e6;
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    for gap in [f64::NAN, -1., f64::INFINITY] {
        assert!(matches!(
            problem.solve(&SolveOptions {
                max_relative_gap: Some(gap),
                ..options.clone()
            }),
            Err(Error::Input(_))
        ));
    }
    // A candidate outside the target is reported but not saved.
    let report = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.),
            ..options.clone()
        })
        .unwrap();
    let candidate = report.schedule.expect("a replayed candidate");
    assert!(report.bound.expect("a finite bound").relative_gap > 0.);
    assert!(candidate.validation.feasible);
    assert!(candidate.time_error.unwrap().converged());
    assert!(problem.schedule().is_none());

    let accepted = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-5),
            ..options.clone()
        })
        .unwrap()
        .reached(1e-5);
    let before = serde_json::to_value(&accepted.schedule).unwrap();
    let outside = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.),
            ..options.clone()
        })
        .unwrap();
    assert!(outside.schedule.is_some());
    assert!(outside.bound.expect("a finite bound").relative_gap > 0.);
    assert_eq!(
        serde_json::to_value(problem.schedule().unwrap()).unwrap(),
        before
    );
    let invalid = SolveOptions {
        time_limit: 0.,
        ..options
    };
    assert!(matches!(
        problem.solve(&SolveOptions {
            max_relative_gap: Some(0.05),
            ..invalid.clone()
        }),
        Err(Error::Input(_))
    ));
    assert_eq!(
        serde_json::to_value(problem.schedule().unwrap()).unwrap(),
        before
    );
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
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let options = SolveOptions::default();
    let schedule = problem.solve(&options).unwrap().schedule.unwrap();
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
        let mut problem = SchedulingProblem::new(&case).unwrap();
        let report = problem.solve(&with_gap(1e-5)).unwrap();
        assert!(report.schedule.is_some());
        let bound = report.bound.as_ref().expect("a finite bound");
        assert!(
            bound.feasible_value <= optimum + 1e-6 && optimum <= bound.upper_bound + 1e-6,
            "{optimum} {bound:?}"
        );
        assert!(bound.relative_gap <= 1e-5);
        assert!(report.first_verified.unwrap() <= report.elapsed);
        assert!(problem.schedule().is_some());
    }
}

#[test]
fn a_bounded_search_without_time_keeps_the_saved_plan() {
    let case = reservoir_case();
    let mut session = SchedulingProblem::new(&case).unwrap();
    let mut options = SolveOptions::default();
    let result = session
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-5),
            ..options.clone()
        })
        .unwrap()
        .reached(1e-5);
    options.time_limit = 1e-9;
    assert!(matches!(
        session.solve(&SolveOptions {
            max_relative_gap: Some(1e-5),
            ..options.clone()
        }),
        Err(Error::TimeLimit)
    ));
    assert_eq!(
        session.schedule().unwrap().objective,
        result.schedule.objective
    );
}
