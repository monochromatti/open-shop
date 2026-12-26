use openshop::*;

fn case() -> ScheduleCase {
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
                name: "Lake".into(),
                storage: Bounds::new(1e6, 4e6),
                initial_storage: 3e6,
                history: Default::default(),
                water_value: 0.001,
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
        vec![0., 1., 2.],
        vec![100., 100.],
    )
}
fn solve(c: &ScheduleCase) -> Schedule {
    let result = SchedulingProblem::new(c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        })
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    result
}
#[test]
fn requested_production_and_maintenance_control_commitment() {
    let mut c = case();
    c.grid = vec![0., 1., 2., 3.];
    c.prices = Series::on_grid(&c.grid, vec![100.; 3]);
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Plan", Quantity::power("Unit"))
                .equal(Series::steps(vec![0., 1., 2.], vec![6., 0., 8.])),
            Limit::new("Maintenance", Quantity::running("Unit"))
                .max(Series::steps(vec![1., 2.], vec![0., 1.])),
        ],
    );
    let result = solve(&c);
    assert_eq!(result.commitment[0], vec![true, false, true]);
    for (&p, wanted) in result.unit_power[0].iter().zip([6., 0., 8.]) {
        assert!((p - wanted).abs() < 1e-5);
    }
}
#[test]
fn changing_power_limits_are_enforced_in_nonlinear_dispatch() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![true; 2]);
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Limit", Quantity::power("Unit"))
                .always()
                .max(Series::steps(vec![0., 1.], vec![8., 10.])),
        ],
    );
    let result = solve(&c);
    for (t, maximum) in [8., 10.].into_iter().enumerate() {
        let head = c.system.reservoirs[0]
            .level
            .level(result.storage[0][t])
            .unwrap()
            - 20.;
        let peak = c.system.units[0]
            .power(result.unit_flow[0][t], head)
            .unwrap();
        assert!((peak - maximum).abs() < 1e-5);
        assert!(result.unit_power[0][t] < peak);
    }
}
#[test]
fn ramp_rates_are_integrated_between_observation_midpoints() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![true; 2]);
    c.system.units[0].history = UnitHistory::running(0., 1.);
    c.system.units[0].history.flow = History::steps(vec![-1., 0.], vec![5.]);
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Limit", Quantity::flow("Unit"))
                .measure(Measure::Rate)
                .max(Series::steps(vec![-0.5, 0., 1.], vec![2., 4., 6.])),
        ],
    );
    let result = solve(&c);
    assert!((result.unit_flow[0][0] - 8.).abs() < 1e-5);
    assert!((result.unit_flow[0][1] - 13.).abs() < 1e-5);
}
#[test]
fn omitted_historical_output_does_not_invent_a_previous_average() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![true; 2]);
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Ramp", Quantity::flow("Unit"))
                .measure(Measure::Rate)
                .window(Window::Intervals)
                .max(0.),
        ],
    );
    let result = solve(&c);
    assert!((result.unit_flow[0][0] - 20.).abs() < 1e-5);
}
#[test]
fn changing_storage_bounds_and_inflow_change_the_schedule() {
    let mut c = case();
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Least storage", Quantity::storage("Lake"))
                .min(Series::steps(vec![1.], vec![2.99e6])),
        ],
    );
    crate::set_inflow(&mut c, "Lake", vec![0., 20.]);
    let result = solve(&c);
    assert_eq!(result.commitment[0], vec![false, true]);
    assert!((result.unit_flow[0][1] - 20.).abs() < 1e-5);
    assert!(result.storage[0].iter().all(|v| *v >= 2.99e6 - 0.001));
}
#[test]
fn tabulated_vertex_levels_enforce_level_ramps() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![true; 2]);
    c.system.reservoirs[0].level = StorageCurve::Table(
        TableCurve::new(vec![1e6, 2.8e6, 3.2e6, 4e6], vec![40., 96., 104., 120.]).unwrap(),
    );
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Drawdown", Quantity::level("Lake"))
                .measure(Measure::Rate)
                .min(-0.5),
        ],
    );
    let result = solve(&c);
    for &q in &result.unit_flow[0] {
        assert!((q - 0.5 / (3600. * 20e-6)).abs() < 1e-4);
    }
}
#[test]
fn scheduled_gate_closure_disconnects_heads() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![false; 2]);
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    c.system.tunnels.push(Tunnel {
        name: "Gate".into(),
        source: "Lake".into(),
        target: "Sea".into(),
        capacity: 50.,
        loss_factor: 1.,
        opening: 1.0.into(),
        discharge_river: None,
        gate_positions: vec![],
        continuous_opening: None,
        opening_history: Default::default(),
        gate_adjustment_cost: 0.,
        passage: None,
    });
    c.system.tunnels[0].opening = Series::steps(vec![0., 1.], vec![0.25, 0.]);
    let result = solve(&c);
    assert!((result.tunnel_flow[0][0] - 5.).abs() < 1e-6);
    assert_eq!(result.tunnel_flow[0][1], 0.);
    assert_eq!(result.head[0][1] - result.head[1][1], 100.);
}
#[test]
fn river_inflows_follow_their_original_release_intervals() {
    let mut c = case();
    c.system.units.clear();
    c.system.plants.clear();
    c.system.rivers.push(River {
        passage: None,
        minimum_flow: 0.,
        switching: Default::default(),
        gate: Bounds::new(0., 1.),
        name: "River".into(),
        source: "Natural".into(),
        target: "Sea".into(),
        capacity: 10.,
        transport: RiverTransport::Fixed { delay: 0.5 },
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: Default::default(),
    });
    c.system.rivers[0].inflow = Series::steps(vec![0., 1.], vec![3., 7.]);
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Capacity", Quantity::flow("River"))
                .always()
                .max(Series::steps(vec![0., 1.], vec![5., 10.])),
        ],
    );
    let result = solve(&c);
    assert_eq!(result.river_release[0], vec![3., 7.]);
    assert!((result.river_arrival_volume[0][0] - 5400.).abs() < 1e-7);
    assert!((result.river_storage[0][2] - 12600.).abs() < 1e-7);
}
#[test]
fn inconsistent_states_and_unrepresented_operating_changes_are_rejected() {
    let mut c = case();
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Limit", Quantity::power("Unit"))
                .always()
                .max(Series::steps(vec![0.5], vec![8.])),
        ],
    );
    assert!(SchedulingProblem::new(&c).is_err());
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Maintenance", Quantity::running("Unit")).max(0.),
            Limit::new("Plan", Quantity::power("Unit")).equal(8.),
        ],
    );
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn the_past_flow_and_power_of_a_plant_are_the_sums_over_its_units() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![true; 2]);
    let unit = &mut c.system.units[0];
    unit.history = UnitHistory::running(0., 1.);
    unit.history.flow = History::steps(vec![-0.5, 0.], vec![5.]);
    unit.history.power = History::steps(vec![-2., 0.], vec![5.]);
    c.previous_interval_hours = Some(2.);
    for quantity in [Quantity::power("Station"), Quantity::flow("Station")] {
        let name = format!("{quantity:?}");
        c.limits
            .push(Limit::new(name, quantity).measure(Measure::Rate).max(2.));
    }
    let result = solve(&c);
    assert!((result.unit_flow[0][0] - 6.5).abs() < 1e-5);
    c.limits.pop();
    let result = solve(&c);
    assert!((result.unit_power[0][0] - 8.).abs() < 1e-5);
}
#[test]
fn shutdown_uses_the_previous_minimum_power_at_a_bound_change() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![false; 2]);
    let unit = &mut c.system.units[0];
    unit.history = UnitHistory::running(0., 1.);
    unit.history.power = History::steps(vec![-1., 0.], vec![5.]);
    crate::set_limits(
        &mut c,
        vec![
            Limit::new("Limit", Quantity::power("Unit"))
                .always()
                .while_running("Unit")
                .min(Series::steps(vec![0.], vec![10.])),
        ],
    );
    c.limits.push(
        Limit::new("Ramp", Quantity::power("Unit"))
            .measure(Measure::Rate)
            .min(0.),
    );
    let result = SchedulingProblem::new(&c)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(!result.validation.feasible);
}
/// The level falls while the unit runs, so one discharge cannot give the same
/// power throughout the interval.
#[test]
fn power_held_at_every_moment_is_not_replaced_by_its_mean() {
    let mut c = case();
    let power = || Limit::new("Power", Quantity::power("Unit")).equal(10.);
    crate::set_limits(&mut c, vec![power()]);
    assert!((solve(&c).unit_power[0][0] - 10.).abs() < 1e-6);
    crate::set_limits(&mut c, vec![power().always()]);
    let options = SolveOptions {
        time_limit: 3.,
        ..Default::default()
    };
    let held = SchedulingProblem::new(&c).unwrap().solve(&options);
    assert!(!held.is_ok_and(|s| s.validation.feasible));
}
#[test]
fn a_value_prescribed_while_running_does_not_start_the_unit() {
    for quantity in [Quantity::power("Unit"), Quantity::flow("Unit")] {
        let mut c = case();
        crate::set_limits(
            &mut c,
            vec![
                Limit::new("Output", quantity)
                    .equal(10.)
                    .while_running("Unit"),
                Limit::new("Maintenance", Quantity::running("Unit"))
                    .max(Series::steps(vec![0., 1.], vec![0., 1.])),
            ],
        );
        let result = solve(&c);
        assert_eq!(result.commitment[0], [false, true]);
        let value = match c.limits[0].quantity {
            Quantity::Power(_) => &result.unit_power,
            _ => &result.unit_flow,
        };
        assert_eq!(value[0][0], 0.);
        assert!((value[0].last().unwrap() - 10.).abs() < 1e-6);
    }
}
#[test]
fn a_sum_counts_a_plant_or_its_units() {
    for quantity in [
        Quantity::Power(vec!["Station".into(), "Unit".into()]),
        Quantity::flows(["Unit", "Station"]),
    ] {
        let mut c = case();
        crate::set_limits(&mut c, vec![Limit::new("Sum", quantity)]);
        assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    }
}

/// A plant and its only unit have the same flow, power and state, so a limit may
/// use a name that they share. With a second unit the name is ambiguous.
#[test]
fn a_plant_may_share_its_name_with_its_only_unit() {
    let mut c = case();
    c.system.units[0].name = "Station".into();
    c.limits = vec![
        Limit::new("Plan", Quantity::running("Station"))
            .equal(Series::steps(vec![0., 1.], vec![1., 0.])),
        Limit::new("Flow", Quantity::flow("Station")).max(10.),
    ];
    let result = solve(&c);
    assert_eq!(result.commitment[0], vec![true, false]);
    assert!((result.unit_flow[0][0] - 10.).abs() < 1e-5);
    let mut second = c.system.units[0].clone();
    second.name = "Second".into();
    c.system.units.push(second);
    assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
}

/// Two units share the cost of starting their plant. Every plan of the three
/// hours is solved, and the search finds the best of them.
#[test]
fn a_plant_is_charged_when_its_first_unit_starts_and_its_last_one_stops() {
    let mut c = case();
    let mut second = c.system.units[0].clone();
    second.name = "Second".into();
    second.efficiency = Efficiency::constant(0.8);
    c.system.units.push(second);
    c.system.reservoirs[0].water_value = 0.02;
    c.grid = vec![0., 1., 2., 3.];
    c.prices = Series::on_grid(&c.grid, vec![110., 60., 135.]);
    c.system.plants[0].switching = Switching {
        startup_cost: 350.0.into(),
        shutdown_cost: Series::steps(vec![0., 2.], vec![150., 80.]),
        ..Default::default()
    };
    let options = SolveOptions::default();
    let mut best = (f64::NEG_INFINITY, 0);
    for bits in 0..64_u32 {
        let mut plan = c.clone();
        for (g, unit) in ["Unit", "Second"].into_iter().enumerate() {
            let on = (0..3).map(|t| bits >> (3 * g + t) & 1 == 1).collect();
            crate::prescribe(&mut plan, unit, on);
        }
        let mut problem = SchedulingProblem::new(&plan).unwrap();
        let schedule = problem.solve(&options).unwrap();
        if !schedule.validation.feasible {
            continue;
        }
        let parts = problem.objective_components(&schedule).unwrap();
        let running = |t: u32| (bits >> t | bits >> (3 + t)) & 1 == 1;
        let (mut starts, mut stops, mut before) = (0., 0., false);
        for t in 0..3 {
            starts += if running(t) && !before { 350. } else { 0. };
            stops += match (before && !running(t), t) {
                (true, 2) => 80.,
                (true, _) => 150.,
                _ => 0.,
            };
            before = running(t);
        }
        assert_eq!((parts.startup_cost, parts.shutdown_cost), (starts, stops));
        if schedule.objective > best.0 {
            best = (schedule.objective, bits);
        }
    }
    let result = SchedulingProblem::new(&c)
        .unwrap()
        .solve_with_gap(&options, 1e-4)
        .unwrap();
    assert!((result.schedule.objective - best.0).abs() < 1e-3 * best.0.abs());
    assert!(result.bound.upper_bound >= best.0 - 1e-6);
    // The best plan starts the plant, and not in every hour.
    assert!(best.1 != 0 && best.1 & 0b111 != 0b111);
}
