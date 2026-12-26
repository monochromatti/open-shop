use openshop::*;

fn case() -> ScheduleCase {
    let mut unit = Unit::new(
        "Unit",
        "Station",
        Bounds::new(2., 20.),
        Bounds::new(1., 25.),
        Bounds::new(1., 110.),
        Efficiency::constant(0.9),
    );
    unit.operation.power_ramp = RampRates {
        up: Some(15.),
        down: Some(8.),
    };
    unit.reserve.up_energy = Some(3.5);
    unit.reserve.down_energy = Some(2.);
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                name: "Lake".into(),
                storage: Bounds::new(0., 1e6),
                initial_storage: 5e5,
                water_value: 0.,
                operation: Default::default(),
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 0.,
                    curvature: 0.,
                },
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
            plants: vec![Plant::new("Station", "Lake", "Sea")],
            units: vec![unit],
            ..Default::default()
        },
        vec![0., 1.],
        vec![10.],
    );
    case.reserve_groups.push(ReserveGroup {
        name: "Spinning".into(),
        units: vec!["Unit".into()],
        up_requirement: 3.,
        down_requirement: 1.,
        up_price: 100.,
        down_price: 50.,
        up_max: Some(5.),
        down_max: Some(5.),
        shortfall_cost: None,
        response_hours: 0.25,
        activation_hours: 1.,
    });
    case
}

#[test]
fn cold_solve_co_optimizes_energy_and_spinning_capacity() {
    let case = case();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem
        .solve(&SolveOptions {
            time_limit: 8.,
            ..Default::default()
        })
        .unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    let reserve = schedule.reserves.as_ref().unwrap();
    assert!((reserve.capacity.up[0][0][0] - 3.5).abs() < 1e-5);
    assert!((reserve.capacity.down[0][0][0] - 2.).abs() < 1e-5);
    assert!((reserve.revenue - 450.).abs() < 1e-4);
    assert!((reserve.up_flow[0][0] - 20.).abs() < 1e-5);
    let parts = problem.objective_components(&schedule).unwrap();
    assert!((parts.total() - schedule.objective).abs() < 1e-6);
    assert!(
        problem
            .reconstruct(&schedule.controls().unwrap())
            .unwrap()
            .validation
            .feasible
    );
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 3.)
        .unwrap();
    assert!(bound.upper_bound >= schedule.objective);
    assert!(bound.relative_gap < 1e-4);
}

#[test]
fn unavailable_unit_includes_shortfall_cost_without_spinning_capacity() {
    let mut case = case();
    case.reserve_groups[0].shortfall_cost = Some(7.);
    case.operations.push(OperationalSeries {
        object: Object::Unit("Unit".into()),
        attribute: Attribute::ReserveAvailable,
        times: vec![0.],
        values: vec![0.],
    });
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem
        .solve(&SolveOptions {
            time_limit: 8.,
            ..Default::default()
        })
        .unwrap();
    assert!(schedule.validation.feasible);
    let reserve = schedule.reserves.unwrap();
    assert!(reserve.revenue.abs() < 1e-7);
    assert!((reserve.shortfall_cost - 28.).abs() < 1e-7);
}

#[test]
fn reserve_reconstruction_uses_station_tailwater_even_for_a_nonprovider() {
    let mut case = case();
    let mut other = case.system.units[0].clone();
    other.name = "Other".into();
    case.system.units.push(other);
    case.system.plants[0].outlet = Some(Passage::new(vec![Element::measured_loss(
        TableCurve::new(vec![0., 40.], vec![0., 8.]).unwrap(),
    )]));
    case.reserve_groups[0].up_requirement = 0.;
    case.reserve_groups[0].down_requirement = 0.;
    let controls = Controls {
        reserve_capacity: Some(ReserveCapacity {
            up: vec![vec![vec![1.]]],
            down: vec![vec![vec![0.]]],
        }),
        head_guess: None,
        commitment: vec![vec![true], vec![true]],
        unit_flow: vec![vec![5.], vec![5.]],
        river_opening: vec![],
        tunnel_opening: vec![],
    };
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    let reserve = schedule.reserves.unwrap();
    let q = [reserve.up_flow[0][0], reserve.up_flow[1][0]];
    let head = 100. - 0.2 * (q[0] + q[1]);
    assert!(q[1] > 5.);
    assert!((0.00981 * 0.9 * head * q[0] - schedule.unit_power[0][0] - 1.).abs() < 1e-8);
    assert!((0.00981 * 0.9 * head * q[1] - schedule.unit_power[1][0]).abs() < 1e-8);
}

#[test]
fn overlapping_reserves_share_response_energy_and_restart_preserves_qualification() {
    let mut case = case();
    case.grid = vec![0., 1., 2.];
    case.prices = vec![10.; 2];
    let mut other = case.reserve_groups[0].clone();
    other.name = "Fast".into();
    other.up_requirement = 0.;
    other.down_requirement = 0.;
    other.response_hours = 0.24;
    case.reserve_groups[0].up_requirement = 1.5;
    case.reserve_groups.push(other);
    case.operations.push(OperationalSeries {
        object: Object::ReserveGroup("Fast".into()),
        attribute: Attribute::ReserveUpRequirement,
        times: vec![1.],
        values: vec![1.],
    });
    let p = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        reserve_capacity: Some(ReserveCapacity {
            up: vec![vec![vec![1.5; 2]], vec![vec![2.; 2]]],
            down: vec![vec![vec![1.; 2]], vec![vec![0.; 2]]],
        }),
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![10.; 2]],
        river_opening: vec![],
        tunnel_opening: vec![],
    };
    let full = p.reconstruct(&controls).unwrap();
    assert!(full.validation.feasible);
    let settings = p.penalty_settings();
    let fast = settings
        .reserves
        .iter()
        .find(|r| r.group == "Fast" && r.start_time == 1.)
        .unwrap();
    assert_eq!(fast.up_requirement, 1.);
    assert_eq!(fast.up_requirement_origin, PenaltyOrigin::OperatingSeries);
    assert_eq!(fast.max_up_shortfall, 0.);

    let mut overcommitted = controls.clone();
    overcommitted.reserve_capacity.as_mut().unwrap().up[1][0][1] = 2.1;
    assert!(!p.reconstruct(&overcommitted).unwrap().validation.feasible);

    let suffix_case = p.restart_case(&full, 1.).unwrap();
    let mut suffix = controls;
    suffix.commitment[0].drain(..1);
    suffix.unit_flow[0].drain(..1);
    let reserve = suffix.reserve_capacity.as_mut().unwrap();
    for hours in reserve.up.iter_mut().chain(&mut reserve.down).flatten() {
        hours.drain(..1);
    }
    let continued = SchedulingProblem::new(&suffix_case)
        .unwrap()
        .reconstruct(&suffix)
        .unwrap();
    assert!(continued.validation.feasible);
    assert!(
        (continued.reserves.unwrap().revenue - full.reserves.as_ref().unwrap().revenue / 2.).abs()
            < 1e-8
    );
}

#[test]
fn spatial_bound_limits_reserve_by_activated_discharge() {
    let mut case = case();
    case.prices[0] = 0.;
    case.system.units[0].operation.flow_ramp.up = Some(4.);
    let reserve = &mut case.reserve_groups[0];
    reserve.up_requirement = 0.;
    reserve.down_requirement = 0.;
    reserve.down_price = 0.;
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem
        .reconstruct(&Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![5.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        })
        .unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 4.)
        .unwrap();
    // The unit can increase discharge by at most 4 × 0.25 m³/s.
    let optimum = 100. * 0.00981 * 100. * 0.9;
    assert!((bound.upper_bound - optimum).abs() < 1e-3, "{bound:?}");
}
