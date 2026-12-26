use openshop::*;

fn case() -> ScheduleCase {
    ScheduleCase {
        limits: vec![crate::held("Unit", true)],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![Reservoir {
                    inflow: Default::default(),
                    name: "Lake".into(),
                    storage: Bounds::new(1e6, 4e6),
                    initial_storage: 3e6,
                    water_value: 0.,
                    history: Default::default(),
                    level: StorageCurve::Polynomial {
                        reference_volume: 0.,
                        elevation: 40.,
                        slope: 20e-6,
                        curvature: 0.,
                    },
                }],
                boundaries: vec![Boundary {
                    name: "Sea".into(),
                    head: 20.0.into(),
                }],
                plants: vec![Plant::new("Station", "Lake", "Sea")],
                units: vec![Unit::new(
                    "Unit",
                    "Station",
                    Bounds::new(5., 20.),
                    Bounds::new(1., 25.),
                    Bounds::new(35., 105.),
                    Efficiency::constant(0.9),
                )],
                ..Default::default()
            },
            vec![0., 0.5, 2.],
            vec![100.; 2],
        )
    }
}
fn stored(minimum: LimitValue) -> Limit {
    Limit::new("Target", Quantity::storage("Lake"))
        .at(2.)
        .min(minimum)
}
fn controls() -> Controls {
    Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![5., 15.]],
        river_withdrawal: vec![],
        river_opening: vec![],
        tunnel_opening: vec![],
    }
}
fn solve(case: &ScheduleCase) -> Schedule {
    SchedulingProblem::new(case)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        })
        .unwrap()
}

#[test]
fn storage_penalty_trades_revenue_against_water_without_relaxing_safety_bounds() {
    let mut c = case();
    c.limits
        .push(stored(LimitValue::priced(3e6, 0.1).within(2e5)));
    let expensive = solve(&c);
    assert!(expensive.validation.feasible, "{:?}", expensive.validation);
    for &q in &expensive.unit_flow[0] {
        assert!((q - 5.).abs() < 1e-4);
    }
    assert!((expensive.limits[1].deviations[0] + 36000.).abs() < 1.);
    assert!((expensive.limits[1].cost - 3600.).abs() < 0.1);
    c.limits[1] = stored(LimitValue::priced(3e6, 0.001).within(2e5));
    let cheap = solve(&c);
    assert!(cheap.validation.feasible, "{:?}", cheap.validation);
    for &q in &cheap.unit_flow[0] {
        assert!((q - 20.).abs() < 1e-4);
    }
    assert!((cheap.limits[1].deviations[0] + 144000.).abs() < 1.);
    assert!((cheap.limits[1].cost - 144.).abs() < 0.01);
    assert!(cheap.objective > expensive.objective);
    assert!(cheap.storage[0].iter().all(|v| (1e6..=4e6).contains(v)));
}

#[test]
fn penalty_costs_affect_integer_proposals_and_nonlinear_revenue_consistently() {
    let mut c = case();
    crate::free_units(&mut c);
    c.limits
        .push(stored(LimitValue::priced(3e6, 0.1).within(2e5)));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.commitment[0].iter().all(|on| !on));
    assert!(s.objective.abs() < 1e-5);
    assert!(s.limits[0].cost.abs() < 1e-5);
}

#[test]
fn discharge_and_power_penalties_use_duration_weighted_assessment_windows() {
    let mut c = case();
    c.limits.push(
        Limit::new("Discharge", Quantity::flow("Unit"))
            .between(0., 2.)
            .min(LimitValue::priced(14., 0.01).within(2.)),
    );
    c.limits.push(
        Limit::new("Plant power", Quantity::power("Station"))
            .between(0., 2.)
            .min(LimitValue::priced(10., 2.).within(10.)),
    );
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls())
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert_eq!(s.limits[1].windows, vec![[0., 2.]]);
    assert!((s.limits[1].values[0] - 12.5).abs() < 1e-9);
    assert!((s.limits[1].deviations[0] + 1.5).abs() < 1e-9);
    assert!((s.limits[1].cost - 108.).abs() < 1e-8);
    let mean_power = (0.5 * s.unit_power[0][0] + 1.5 * s.unit_power[0][1]) / 2.;
    let power_penalty = (10. - mean_power).max(0.) * 2. * 2.;
    assert!((s.limits[2].cost - power_penalty).abs() < 1e-8);
    let gross = 100. * (0.5 * s.unit_power[0][0] + 1.5 * s.unit_power[0][1]);
    assert!((s.objective - (gross - 108. - power_penalty)).abs() < 1e-8);
}

#[test]
fn measured_level_targets_use_actual_storage_curve_and_bounded_deviations() {
    let mut c = case();
    c.system.reservoirs[0].level = StorageCurve::Table(
        TableCurve::new(vec![1e6, 2e6, 3e6, 4e6], vec![60., 80., 100., 120.]).unwrap(),
    );
    let level = |minimum: LimitValue| {
        Limit::new("Level", Quantity::level("Lake"))
            .at(2.)
            .min(minimum)
    };
    c.limits
        .push(level(LimitValue::priced(100., 1e4).within(5.)));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_flow[0][0] - 5.).abs() < 1e-4 && (s.unit_flow[0][1] - 5.).abs() < 1e-4);
    assert!((s.limits[1].deviations[0] + 0.72).abs() < 1e-5);
    assert!((s.limits[1].cost - 7200.).abs() < 0.1);
    c.limits[1] = level(LimitValue::priced(100., 1e4).within(0.5));
    let failed = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&s.controls().unwrap())
        .unwrap();
    assert!(!failed.validation.feasible);
    assert!(failed.validation.operating_limits > 0.);
}

#[test]
fn upper_targets_cost_the_least_deviation_and_passed_times_are_ignored() {
    let mut c = case();
    let upper = |allowance: f64| {
        Limit::new("Upper storage target", Quantity::storage("Lake"))
            .at(0.)
            .max(LimitValue::priced(2.9e6, 0.01).within(allowance))
    };
    c.limits.push(upper(1e5));
    c.limits.push(
        Limit::new("Passed", Quantity::storage("Lake"))
            .at(-1.)
            .min(4e6),
    );
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls())
        .unwrap();
    assert!(s.validation.feasible);
    assert!((s.limits[1].deviations[0] - 1e5).abs() < 1e-8);
    assert!((s.limits[1].cost - 1000.).abs() < 1e-8);
    assert!(s.limits[2].windows.is_empty());
    assert_eq!(s.limits[2].cost, 0.);
    c.limits[1] = upper(0.);
    assert!(
        !SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&controls())
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn invalid_limits_are_rejected_before_optimization() {
    let priced = |price: f64| LimitValue::priced(3e6, price);
    let storage = |name: &str, time: f64, minimum: LimitValue| {
        Limit::new("Target", Quantity::storage(name))
            .at(time)
            .min(minimum)
    };
    let mut unpriced = LimitValue::from(3e6);
    unpriced.allowance = Some(1.);
    for limit in [
        storage("Lake", 2., priced(0.)),
        storage("Lake", 2., priced(f64::INFINITY)),
        storage("Lake", 2., priced(0.1).within(-1.)),
        storage("Lake", 2., unpriced),
        storage("missing", 2., priced(0.1)),
        // The time is not on the control grid.
        storage("Lake", 1., priced(0.1)),
        storage("Lake", 2., priced(0.1)).max(1.),
        // The earlier power is unknown.
        Limit::new("Power", Quantity::power("Unit"))
            .between(-1., 0.5)
            .min(1.),
        // One interval cannot vary at a price at every moment.
        Limit::new("Moment", Quantity::storage("Lake")).min(priced(0.1)),
        Limit::new("Gate", Quantity::opening("Station")).min(0.5),
        Limit::new("Rate", Quantity::storage("Lake"))
            .measure(Measure::Rate)
            .min(1.),
    ] {
        let mut c = case();
        c.limits.push(limit.clone());
        assert!(
            matches!(SchedulingProblem::new(&c), Err(Error::Input(_))),
            "{limit:?}"
        );
    }
    let mut c = case();
    crate::set_limits(&mut c, vec![storage("Lake", 2., 1e6.into()); 2]);
    assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
}

#[test]
fn aggregate_discharge_targets_sum_all_units_before_time_averaging() {
    let mut c = case();
    let mut second = c.system.units[0].clone();
    second.name = "Second".into();
    c.system.units.push(second);
    crate::prescribe(&mut c, "Second", vec![true; 2]);
    c.limits.push(
        Limit::new("Discharge", Quantity::flow("Station"))
            .between(0., 2.)
            .min(LimitValue::priced(24., 0.01).within(2.)),
    );
    let mut input = controls();
    input.commitment.push(vec![true; 2]);
    input.unit_flow.push(vec![10.; 2]);
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&input)
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.limits[2].deviations[0] + 1.5).abs() < 1e-9);
    assert!((s.limits[2].cost - 108.).abs() < 1e-8);
}

#[test]
fn an_unpriced_target_is_met_and_no_price_buys_storage_outside_the_reservoir() {
    let mut c = case();
    c.limits.push(stored(2.94e6.into()));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.storage[0][2] - 2.94e6).abs() < 0.1);
    assert!(s.limits[1].deviations[0] > -0.1 && s.limits[1].cost == 0.);
    c.system.reservoirs[0].storage.min = 2.98e6;
    c.limits[1] = stored(LimitValue::priced(3e6, 0.001));
    let failed = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&s.controls().unwrap())
        .unwrap();
    assert!(!failed.validation.feasible);
    assert!(failed.storage[0][2] < c.system.reservoirs[0].storage.min);
}

#[test]
fn prepared_penalties_and_objective_match_the_physical_costs() {
    let mut c = case();
    c.system.reservoirs[0].water_value = 0.01;
    c.system.units[0].switching.startup_cost = 17.0.into();
    c.limits.push(
        Limit::new("Discharge", Quantity::flow("Unit"))
            .between(0., 0.5)
            .min(LimitValue::priced(8., 0.2)),
    );
    let problem = SchedulingProblem::new(&c).unwrap();
    let mut schedule = problem.reconstruct(&controls()).unwrap();
    assert!(schedule.validation.feasible);
    let original = schedule.objective;
    schedule.objective = -1.;
    schedule.limits[1].cost = 0.;
    let parts = problem.objective_components(&schedule).unwrap();
    assert_eq!(parts.startup_cost, 17.);
    assert!((parts.limit_cost - (8. - 5.) * 1800. * 0.2).abs() < 1e-8);
    let inventory_change = -(5. * 1800. + 15. * 5400.);
    assert!((parts.reservoir_value - 0.01 * inventory_change).abs() < 1e-8);
    assert!((parts.total() - original).abs() < 1e-8);
    schedule.unit_power.clear();
    assert!(problem.objective_components(&schedule).is_err());
}

#[test]
fn energy_value_uses_cubic_metres_and_explicit_downstream_value() {
    let factor = energy_conversion_factor(120., 0.90).unwrap();
    assert!((factor - 0.0002943).abs() < 1e-15);
    let value = volume_water_value(30., factor, 0.0060168).unwrap();
    assert!((value - 0.0148458).abs() < 1e-15);
    assert!(energy_conversion_factor(120., 1.01).is_err());
    assert!(volume_water_value(30., -factor, 0.).is_err());
}

#[test]
fn objective_bound_accounts_for_unavoidable_storage_and_level_costs() {
    let mut case = case();
    case.prices = 0.0.into();
    case.system.reservoirs[0].level = StorageCurve::Table(
        TableCurve::new(vec![1e6, 2.9e6, 3e6, 4e6], vec![60., 90., 100., 120.]).unwrap(),
    );
    crate::set_limits(
        &mut case,
        vec![
            Limit::new("Plan", Quantity::flow("Unit"))
                .equal(Series::steps(vec![0., 0.5], vec![5., 15.])),
            stored(LimitValue::priced(3e6, 0.001).within(2e5)),
            Limit::new("Final level", Quantity::level("Lake"))
                .at(2.)
                .min(LimitValue::priced(100., 3.).within(20.)),
        ],
    );
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.reconstruct(&controls()).unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    // Exactly 90,000 m³ must be discharged. The final level is 91 m.
    assert!((schedule.objective + 117.).abs() < 1e-8);
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 3.)
        .unwrap();
    assert!(bound.absolute_gap < 1e-3, "{bound:?}");
}
