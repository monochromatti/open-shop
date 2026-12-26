//! Boundaries whose water level changes over time, such as a tide.
use openshop::*;

const TIDE: [f64; 4] = [2., -2., 3., -1.];

fn lake(level: f64) -> Reservoir {
    Reservoir {
        name: "Lake".into(),
        storage: Bounds::new(1e6, 4e6),
        initial_storage: 3e6,
        inflow: Default::default(),
        history: Default::default(),
        water_value: 0.,
        level: StorageCurve::Polynomial {
            reference_volume: 3e6,
            elevation: level,
            slope: 1e-6,
            curvature: 0.,
        },
    }
}

fn grid() -> Vec<f64> {
    vec![0., 1., 2., 3., 4.]
}

fn sea() -> Boundary {
    Boundary {
        name: "Sea".into(),
        head: Series::on_grid(&grid(), TIDE.to_vec()),
    }
}

/// A station by the sea, with little head compared with the tide.
fn station() -> ScheduleCase {
    let unit = Unit::new(
        "Unit",
        "Station",
        Bounds::new(5., 20.),
        Bounds::new(0., 25.),
        Bounds::new(1., 30.),
        Efficiency::constant(0.9),
    );
    let system = HydroSystem {
        reservoirs: vec![lake(12.)],
        boundaries: vec![sea()],
        plants: vec![Plant::new("Station", "Lake", "Sea")],
        units: vec![unit],
        ..Default::default()
    };
    ScheduleCase::new(system, grid(), vec![100.; 4])
}

/// A tunnel between the lake and the sea, with friction 0.02 Q|Q|.
fn strait(level: f64) -> ScheduleCase {
    let system = HydroSystem {
        reservoirs: vec![lake(level)],
        boundaries: vec![sea()],
        tunnels: vec![Tunnel::new(
            "Strait",
            "Lake",
            "Sea",
            40.,
            Element::loss(0.02),
        )],
        ..Default::default()
    };
    ScheduleCase::new(system, grid(), vec![0.; 4])
}

fn controls(flow: Vec<Vec<f64>>, tunnels: usize) -> Controls {
    Controls {
        reserve_capacity: None,
        commitment: flow
            .iter()
            .map(|row| row.iter().map(|q| *q > 0.).collect())
            .collect(),
        unit_flow: flow,
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 4]; tunnels],
        head_guess: None,
    }
}

fn mean(row: &[f64], grid: &[f64], hour: usize) -> f64 {
    grid.windows(2)
        .zip(row)
        .filter(|(w, _)| w[0] >= hour as f64 && w[1] <= hour as f64 + 1.)
        .map(|(w, x)| (w[1] - w[0]) * x)
        .sum()
}

#[test]
fn power_follows_the_tide() {
    let case = station();
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem
        .reconstruct(&controls(vec![vec![10.; 4]], 0))
        .unwrap();
    assert!(schedule.validation.feasible);
    for (hour, tide) in TIDE.into_iter().enumerate() {
        // The lake falls by 10 m³/s · 3600 s · 1e-6 m/m³ each hour.
        let level = 12. - 0.036 * (hour as f64 + 0.5);
        let expected = 0.00981 * 0.9 * 10. * (level - tide);
        let power = mean(&schedule.unit_power[0], schedule.time.unit_power(0), hour);
        assert!((power - expected).abs() < 1e-9, "{power} {expected}");
    }
    let (_, error) = problem
        .validate_replay(&schedule, &TimeAccuracy::default())
        .unwrap();
    assert!(error.converged(), "{error:?}");
}

#[test]
fn a_tunnel_reverses_when_the_sea_rises_above_the_lake() {
    let case = strait(0.);
    let schedule = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls(vec![], 1))
        .unwrap();
    assert!(schedule.validation.feasible);
    let edges = schedule.time.tunnel(0);
    for (hour, tide) in TIDE.into_iter().enumerate() {
        let flow = mean(&schedule.tunnel_flow[0], edges, hour);
        assert!(flow * tide < 0., "{flow} at {tide} m");
        let level = mean(&schedule.head[0], schedule.time.node(0), hour);
        assert!((level - tide - 0.02 * flow * flow.abs()).abs() < 2e-3);
    }
    // What the lake gains has passed through the tunnel.
    let gained = schedule.storage[0].last().unwrap() - schedule.storage[0][0];
    let passed: f64 = (0..4)
        .map(|h| mean(&schedule.tunnel_flow[0], edges, h))
        .sum();
    assert!((gained + 3600. * passed).abs() < 1e-4);
}

#[test]
fn the_plan_runs_at_low_tide_and_the_bound_holds() {
    let mut case = station();
    // Enough water for two hours at full discharge.
    case.system.reservoirs[0].storage.min = 3e6 - 2. * 20. * 3600.;
    let options = SolveOptions {
        time_limit: 20.,
        ..Default::default()
    };
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .solve_with_gap(&options, 0.02)
        .unwrap();
    let schedule = result.schedule;
    assert!(schedule.validation.feasible);
    assert!(result.bound.upper_bound >= schedule.objective);
    let flow: Vec<_> = (0..4)
        .map(|h| mean(&schedule.unit_flow[0], schedule.time.unit_flow(0), h))
        .collect();
    assert!(flow[1] > 19.9 && flow[3] > 19.9, "{flow:?}");
    assert!(flow[0] + flow[2] < 0.1, "{flow:?}");
}

#[test]
fn a_limit_on_the_head_sees_the_tide() {
    let mut case = station();
    case.limits = vec![
        Limit::new("Head", Quantity::head("Lake", "Sea"))
            .min(12.)
            .while_running("Unit"),
    ];
    let schedule = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(schedule.validation.feasible);
    assert_eq!(schedule.commitment[0], [false, true, false, true]);
}

#[test]
fn a_restart_and_a_finer_grid_keep_the_tide() {
    let case = station();
    let problem = SchedulingProblem::new(&case).unwrap();
    let plan = controls(vec![vec![10.; 4]], 0);
    let whole = problem.reconstruct(&plan).unwrap();
    let rest = problem.restart_case(&whole, 2.).unwrap();
    let tail = controls(vec![vec![10.; 2]], 0);
    let tail = SchedulingProblem::new(&rest)
        .unwrap()
        .reconstruct(&tail)
        .unwrap();
    for (hour, power) in [(2, tail.unit_power[0][0]), (3, tail.unit_power[0][1])] {
        assert!((power - whole.unit_power[0][hour]).abs() < 1e-9);
    }
    let fine: Vec<_> = (0..=8).map(|k| f64::from(k) / 2.).collect();
    let refined = case.with_grid(fine.clone()).unwrap();
    let schedule = SchedulingProblem::new(&refined)
        .unwrap()
        .reconstruct(&plan.on_grid(&case.grid, &fine).unwrap())
        .unwrap();
    assert!((schedule.objective - whole.objective).abs() < 1e-6);
}

#[test]
fn a_level_must_cover_the_horizon_on_its_grid() {
    for head in [
        Series::steps(vec![1.], vec![2.]),
        Series::steps(vec![0., 0.5], vec![2., 3.]),
        f64::NAN.into(),
    ] {
        let mut case = station();
        case.system.boundaries[0].head = head;
        assert!(matches!(
            SchedulingProblem::new(&case),
            Err(Error::Input(_))
        ));
    }
}
