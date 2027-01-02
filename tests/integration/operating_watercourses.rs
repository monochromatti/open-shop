use crate::parity_fixtures::check_water;
use straum::*;

fn controls(case: &ScheduleCase, flow: Vec<Vec<f64>>) -> Controls {
    let intervals = case.grid.len() - 1;
    Controls {
        commitment: flow
            .iter()
            .map(|row| row.iter().map(|q| *q > 0.).collect())
            .collect(),
        unit_flow: flow,
        tunnel_opening: vec![vec![1.; intervals]; case.system.tunnels.len()],
        river_withdrawal: vec![vec![0.; intervals]; case.system.rivers.len()],
        ..Default::default()
    }
}

#[test]
fn side_station_draws_from_the_shared_headrace_during_a_main_unit_outage() {
    let mut case: ScheduleCase = serde_json::from_str(include_str!(
        "../../examples/data/operating/forked_headrace.json"
    ))
    .unwrap();
    let problem = Problem::new(&case).unwrap();
    let intervals = case.grid.len() - 1;
    let mut main = vec![12.; intervals];
    let availability = &case.limits[0].max.as_ref().unwrap().value;
    for (q, &hour) in main.iter_mut().zip(&case.grid) {
        if availability.at(hour) == Some(0.) {
            *q = 0.;
        }
    }
    let run = |q| {
        problem
            .reconstruct(&controls(&case, vec![main.clone(), vec![q; intervals]]))
            .unwrap()
    };
    let both = run(4.);
    let solo = run(0.);
    assert!(both.validation.feasible, "{:?}", both.validation);
    assert!(solo.validation.feasible, "{:?}", solo.validation);
    check_water(&case, &both).unwrap();
    assert!(both.unit_head[0][0] < solo.unit_head[0][0] - 0.5);
    for ((&feed, &main_branch), &side_branch) in both.tunnel_flow[0]
        .iter()
        .zip(&both.tunnel_flow[1])
        .zip(&both.tunnel_flow[2])
    {
        assert!((feed - main_branch - side_branch).abs() < 1e-6);
    }
    assert!(both.unit_power[1][4] > 0.);
    let keep_main_running = controls(&case, vec![vec![12.; intervals], vec![4.; intervals]]);
    let with_outage = problem.reconstruct(&keep_main_running).unwrap();
    let violations = problem.violations(&with_outage).unwrap();
    assert!(violations.iter().any(|v| v.name == case.limits[0].name));
    case.limits.clear();
    let without_outage = Problem::new(&case)
        .unwrap()
        .reconstruct(&keep_main_running)
        .unwrap();
    assert!(
        without_outage.validation.feasible,
        "{:?}",
        without_outage.validation
    );
}

#[test]
fn storm_spill_preserves_pre_horizon_arrivals_and_later_transit_water() {
    let mut case: ScheduleCase = serde_json::from_str(include_str!(
        "../../examples/data/operating/routed_cascade.json"
    ))
    .unwrap();
    let run = |case: &ScheduleCase| {
        let problem = Problem::new(case).unwrap();
        let intervals = case.grid.len() - 1;
        let schedule = problem
            .reconstruct(&controls(
                case,
                vec![vec![7.; intervals], vec![8.; intervals]],
            ))
            .unwrap();
        assert!(
            schedule.validation.feasible,
            "{:?}",
            problem.violations(&schedule)
        );
        check_water(case, &schedule).unwrap();
        schedule
    };
    let scheduled = run(&case);
    assert!(scheduled.tunnel_flow[0][0].abs() < 1e-6);
    assert!(scheduled.tunnel_flow[0].iter().any(|&q| q > 1.));
    assert!(scheduled.river_arrival_volume[0][0] > 0.);
    assert!(scheduled.river_storage[0].last().unwrap() > &0.);

    let problem = Problem::new(&case).unwrap();
    let intervals = case.grid.len() - 1;
    let idle = problem
        .reconstruct(&controls(
            &case,
            vec![vec![7.; intervals], vec![0.; intervals]],
        ))
        .unwrap();
    let violations = problem.violations(&idle).unwrap();
    assert!(violations.iter().any(|v| v.name == case.limits[0].name));

    // Without pre-horizon release nothing can reach the lower lake before the spill.
    case.system.rivers[0].history = History::steps(vec![-72., 0.], vec![0.]);
    let dry = run(&case);
    assert!(dry.river_arrival_volume[0][0].abs() < 1e-6);
    assert!(dry.storage[1].last().unwrap() < scheduled.storage[1].last().unwrap());
    assert!(dry.river_storage[0].last().unwrap() > &0.);
}
