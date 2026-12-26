use openshop::*;

fn pumped_case() -> ScheduleCase {
    let reservoirs = vec![
        Reservoir {
            inflow: Default::default(),
            history: Default::default(),
            name: "Upper".into(),
            storage: Bounds::new(1e6, 20e6),
            initial_storage: 5e6,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 299.5,
                slope: 0.1e-6,
                curvature: 0.,
            },
            water_value: 0.018,
        },
        Reservoir {
            inflow: Default::default(),
            history: Default::default(),
            name: "Lower".into(),
            storage: Bounds::new(1e6, 20e6),
            initial_storage: 15e6,
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: 48.5,
                slope: 0.1e-6,
                curvature: 0.,
            },
            water_value: 0.001,
        },
    ];
    let mut turbine = Unit::new(
        "Turbine",
        "Generating",
        Bounds::new(20., 20.),
        Bounds::new(40., 60.),
        Bounds::new(200., 300.),
        Efficiency::constant(0.91),
    );
    turbine.switching.startup_cost = 10.0.into();
    let mut pump = Unit::new(
        "Pump",
        "Pumping",
        Bounds::new(20., 20.),
        Bounds::new(50., 65.),
        Bounds::new(200., 300.),
        Efficiency::constant(0.88),
    );
    pump.mode = UnitMode::Pump;
    pump.electrical_efficiency = 0.96.into();
    pump.switching.startup_cost = 10.0.into();
    ScheduleCase {
        limits: vec![
            crate::held("Turbine", true).equal(Series::steps(vec![0., 2.], vec![0., 1.])),
            crate::held("Pump", true).equal(Series::steps(vec![0., 2.], vec![1., 0.])),
        ],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs,
                plants: vec![
                    Plant::new("Generating", "Upper", "Lower"),
                    Plant::new("Pumping", "Lower", "Upper"),
                ],
                units: vec![turbine, pump],
                commitment_exclusions: vec![CommitmentExclusion {
                    name: "Reversible".into(),
                    groups: vec![vec!["Turbine".into()], vec!["Pump".into()]],
                }],
                ..Default::default()
            },
            vec![0., 1., 2., 3., 4.],
            vec![10., 15., 110., 120.],
        )
    }
}
#[test]
fn pumped_cycle_conserves_water_and_pays_for_electrical_input() {
    let case = pumped_case();
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let expected = [5e6, 5.072e6, 5.144e6, 5.072e6, 5e6];
    for (t, &volume) in expected.iter().enumerate() {
        assert!(
            (result.storage[0][t] - volume).abs() < 1e-4,
            "{:?}",
            result.storage
        );
        assert!((result.storage[0][t] + result.storage[1][t] - 20e6).abs() < 1e-5);
    }
    let mut value = -20.;
    let mut produced = 0.;
    let mut consumed = 0.;
    for t in 0..4 {
        let head = 251.
            + 0.1e-6
                * (result.storage[0][t] + result.storage[0][t + 1]
                    - result.storage[1][t]
                    - result.storage[1][t + 1])
                / 2.;
        if t < 2 {
            let p = 0.00981 * 20. * head / (0.88 * 0.96);
            assert!((result.unit_power[1][t] - p).abs() < 1e-7);
            value -= case.prices.at(case.grid[t]).unwrap() * p;
            consumed += p;
        } else {
            let p = 0.00981 * 20. * head * 0.91;
            assert!((result.unit_power[0][t] - p).abs() < 1e-7);
            value += case.prices.at(case.grid[t]).unwrap() * p;
            produced += p;
        }
    }
    assert!(produced < consumed);
    let net = result.net_power(&case).unwrap();
    assert!(net[0] < 0. && net[2] > 0.);
    assert!((result.objective - value).abs() < 1e-5);
}
#[test]
fn commitment_search_can_choose_pumping_then_generation() {
    let mut case = pumped_case();
    crate::free_units(&mut case);
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 4.,
            ..Default::default()
        })
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert_eq!(result.commitment[0], vec![false, false, true, true]);
    assert_eq!(result.commitment[1], vec![true, true, false, false]);
}
#[test]
fn fixed_speed_pump_flow_follows_storage_and_shared_tailwater() {
    let mut case = pumped_case();
    case.system.units.remove(0);
    case.system.plants.remove(0);
    case.system.commitment_exclusions.clear();
    case.system.reservoirs[0].initial_storage = 10e6;
    case.system.reservoirs[1].initial_storage = 10e6;
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 90.,
        slope: 1e-6,
        curvature: 0.,
    };
    case.system.reservoirs[1].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: -10.,
        slope: 1e-6,
        curvature: 0.,
    };
    case.system.plants[0].outlet = Some(Passage::new(vec![Element::measured_loss(
        TableCurve::new(vec![0., 20.], vec![0., 1.]).unwrap(),
    )]));
    let pump = &mut case.system.units[0];
    pump.flow = Bounds::new(9., 11.);
    pump.power = Bounds::new(1., 20.);
    pump.head = Bounds::new(90., 110.);
    pump.electrical_efficiency = 0.95.into();
    pump.pump_characteristic = Some(
        PumpCharacteristic::new(
            vec![90., 100., 110.],
            vec![10.2, 10., 9.8],
            vec![0.845, 0.85, 0.855],
            Extrapolation::Error,
        )
        .unwrap(),
    );
    case.grid = vec![0., 0.5, 1.25, 2.];
    case.prices = Series::on_grid(&case.grid, vec![-50., 20., -50.]);
    crate::free_units(&mut case);
    crate::prescribe(&mut case, "Pump", vec![true, false, true]);
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let mut upper = 10e6;
    let mut lower = 10e6;
    for t in 0..3 {
        let dt = case.grid[t + 1] - case.grid[t];
        let h0 = 100. + (upper - lower) * 1e-6;
        let k = 0.05 + 0.0036 * dt;
        let q = if t == 1 {
            0.
        } else {
            (12. - 0.02 * h0) / (1. + 0.02 * k)
        };
        let h = h0 + k * q;
        let eta = 0.8 + 0.0005 * h;
        let p = 0.00981 * q * h / (eta * 0.95);
        assert!((result.unit_flow[0][t] - q).abs() < 1e-6);
        assert!((result.unit_power[0][t] - p).abs() < 1e-6);
        upper += 3600. * dt * q;
        lower -= 3600. * dt * q;
        assert!((result.storage[0][t + 1] - upper).abs() < 0.01);
        assert!((result.storage[1][t + 1] - lower).abs() < 0.01);
    }
}
#[test]
fn plant_caps_apply_to_parallel_units_and_share_the_outlet_level() {
    let mut case = pumped_case();
    case.system.units.remove(1);
    case.system.plants.remove(1);
    case.system.commitment_exclusions.clear();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    crate::free_units(&mut case);
    let station = case.system.plants[0].name.clone();
    crate::set_limits(
        &mut case,
        vec![
            Limit::new("Station flow", Quantity::flow(&station)).max(25.),
            Limit::new("Station power", Quantity::power(&station))
                .always()
                .max(55.),
        ],
    );
    case.system.plants[0].outlet = Some(Passage::new(vec![Element::measured_loss(
        TableCurve::new(vec![0., 40.], vec![0., 4.]).unwrap(),
    )]));
    let unit = &mut case.system.units[0];
    unit.flow = Bounds::new(5., 20.);
    unit.power = Bounds::new(1., 60.);
    let mut parallel = unit.clone();
    parallel.name = "Parallel".into();
    case.system.units.push(parallel);
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        })
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let initial_head = 250. - 0.1 * result.plant_flow[0][0];
    let initial_power: f64 = case
        .system
        .units
        .iter()
        .enumerate()
        .map(|(g, u)| u.power(result.unit_flow[g][0], initial_head).unwrap())
        .sum();
    assert!((initial_power - 55.).abs() < 1e-4);
    assert!(result.plant_power[0][0] < initial_power);
    assert!(result.plant_flow[0][0] <= 25. + 1e-6);
    assert!((result.unit_head[0][0] - result.unit_head[1][0]).abs() < 1e-8);
    // A limit on the mean permits more power at the start of the interval.
    case.limits[1].window = None;
    let mean = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(mean.validation.feasible, "{:?}", mean.validation);
    assert!((mean.plant_power[0][0] - 55.).abs() < 1e-4);
    assert!(mean.objective > result.objective);
}
#[test]
fn invalid_modes_and_conflicting_prescribed_commitments_are_rejected() {
    let mut case = pumped_case();
    crate::prescribe(&mut case, "Turbine", vec![true; 4]);
    assert!(SchedulingProblem::new(&case).is_err());
}

/// A generator whose electrical efficiency table covers only its on-state
/// range [5, 10] MW, below a lake at a constant 100 m level.
fn minimum_power_case(table: TableCurve) -> ScheduleCase {
    let mut unit = Unit::new(
        "Unit",
        "Plant",
        Bounds::new(1., 15.),
        Bounds::new(5., 10.),
        Bounds::new(50., 150.),
        Efficiency::constant(0.9),
    );
    unit.electrical_efficiency = table.into();
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
                history: Default::default(),
                name: "Lake".into(),
                storage: Bounds::new(0., 1e6),
                initial_storage: 5e5,
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 0.,
                    curvature: 0.,
                },
                water_value: 0.005,
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.0.into(),
            }],
            plants: vec![Plant::new("Plant", "Lake", "Sea")],
            units: vec![unit],
            ..Default::default()
        },
        vec![0., 1., 2.],
        vec![1., 100.],
    )
}

#[test]
fn an_electrical_efficiency_table_needs_only_the_on_state_power_range() {
    let table = TableCurve::new(vec![5., 10.], vec![0.9, 0.95]).unwrap();
    let case = minimum_power_case(table);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let s = problem.solve(&SolveOptions::default()).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    // Low price: off with exactly zero power and flow. High price: full power,
    // with shaft power 10 / 0.95 MW delivered by 0.00981 q 100 m 0.9.
    assert_eq!((s.unit_power[0][0], s.unit_flow[0][0]), (0., 0.));
    assert!((s.unit_power[0][1] - 10.).abs() < 1e-5);
    let flow = 10. / 0.95 / (0.00981 * 100. * 0.9);
    assert!((s.unit_flow[0][1] - flow).abs() < 1e-5);
    assert!((s.storage[0][2] - 5e5 + 3600. * s.unit_flow[0][1]).abs() < 1e-6);
    let (fine, error) = problem
        .validate_replay(&s, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
    // The objective bound never evaluates the table in the off state.
    let bounded = SchedulingProblem::new(&case)
        .unwrap()
        .solve_with_gap(&SolveOptions::default(), 1e-4)
        .unwrap();
    assert!(bounded.bound.upper_bound >= s.objective - 1e-6);
    assert!(bounded.bound.upper_bound - s.objective < 1e-3 * s.objective.abs());
}

#[test]
fn electrical_efficiency_gaps_in_the_on_state_range_are_rejected() {
    let rejected = |x: Vec<f64>, y: Vec<f64>| {
        SchedulingProblem::new(&minimum_power_case(TableCurve::new(x, y).unwrap())).is_err()
    };
    // Starts above p_min = 5 MW.
    assert!(rejected(vec![6., 10.], vec![0.9, 0.95]));
    // Ends below p_max = 10 MW.
    assert!(rejected(vec![5., 9.], vec![0.9, 0.95]));
    // P / η(P) decreases on the on-state range: intercept 0.2 - 5 * 0.14 < 0.
    assert!(rejected(vec![5., 10.], vec![0.2, 0.9]));
    // Segments below p_min are never used, even where P / η(P) falls there:
    // shaft 6 MW on η = 0.9 + 0.01 (P − 5) needs P = 5.1 / 0.94.
    let low = TableCurve::new(vec![2., 5., 10.], vec![0.05, 0.9, 0.95]).unwrap();
    let case = minimum_power_case(low);
    assert!(SchedulingProblem::new(&case).is_ok());
    let unit = &case.system.units[0];
    let p = unit.power(6. / (0.00981 * 100. * 0.9), 100.).unwrap();
    assert!((p - 5.1 / 0.94).abs() < 1e-9, "{p}");
    // A table from zero remains valid for a unit that may run at zero power.
    let mut case = minimum_power_case(TableCurve::new(vec![0., 10.], vec![0.8, 0.95]).unwrap());
    case.system.units[0].power.min = 0.;
    assert!(SchedulingProblem::new(&case).is_ok());
}

/// The fixed-speed pump fixture above, with a motor efficiency table over
/// electrical input in MW instead of a constant motor efficiency.
fn motor_curve_case(motor: TableCurve) -> ScheduleCase {
    let mut case = pumped_case();
    case.system.units.remove(0);
    case.system.plants.remove(0);
    case.system.commitment_exclusions.clear();
    case.system.reservoirs[0].initial_storage = 10e6;
    case.system.reservoirs[1].initial_storage = 10e6;
    for (r, elevation) in [(0, 90.), (1, -10.)] {
        case.system.reservoirs[r].level = StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation,
            slope: 1e-6,
            curvature: 0.,
        };
    }
    let pump = &mut case.system.units[0];
    pump.flow = Bounds::new(9., 11.);
    pump.power = Bounds::new(1., 20.);
    pump.head = Bounds::new(90., 110.);
    pump.electrical_efficiency = motor.into();
    pump.pump_characteristic = Some(
        PumpCharacteristic::new(
            vec![90., 100., 110.],
            vec![10.2, 10., 9.8],
            vec![0.845, 0.85, 0.855],
            Extrapolation::Error,
        )
        .unwrap(),
    );
    case.grid = vec![0., 0.5, 1.25, 2.];
    case.prices = Series::on_grid(&case.grid, vec![-50., 20., -50.]);
    crate::free_units(&mut case);
    crate::prescribe(&mut case, "Pump", vec![true, false, true]);
    case
}

#[test]
fn a_pump_motor_table_sets_electrical_input_without_changing_the_water() {
    let mut schedules = vec![];
    for motor in [
        TableCurve::new(vec![1., 20.], vec![0.90, 0.96]).unwrap(),
        TableCurve::new(vec![0., 10., 25.], vec![0.80, 0.88, 0.93]).unwrap(),
    ] {
        let case = motor_curve_case(motor.clone());
        let mut problem = SchedulingProblem::new(&case).unwrap();
        let s = problem.solve(&SolveOptions::default()).unwrap();
        assert!(s.validation.feasible, "{:?}", s.validation);
        let mut upper = 10e6;
        let mut lower = 10e6;
        for t in 0..3 {
            let dt = case.grid[t + 1] - case.grid[t];
            // Lift and flow follow the pump characteristic, as in the
            // constant-efficiency fixture; the motor does not enter them.
            // Mean lift rises by 0.0036 dt m per m³/s while pumping.
            let h0 = 100. + (upper - lower) * 1e-6;
            let k = 0.0036 * dt;
            let q = if t == 1 {
                0.
            } else {
                (12. - 0.02 * h0) / (1. + 0.02 * k)
            };
            let h = h0 + k * q;
            assert!((s.unit_flow[0][t] - q).abs() < 1e-6);
            let p = s.unit_power[0][t];
            if t == 1 {
                assert_eq!(p, 0.);
            } else {
                // Electrical input times motor efficiency is the shaft power.
                let shaft = 0.00981 * q * h / (0.8 + 0.0005 * h);
                assert!((p * motor.value(p).unwrap() - shaft).abs() < 1e-6);
            }
            upper += 3600. * dt * q;
            lower -= 3600. * dt * q;
            assert!((s.storage[0][t + 1] - upper).abs() < 0.01);
            assert!((s.storage[0][t + 1] + s.storage[1][t + 1] - 20e6).abs() < 1e-4);
        }
        let (fine, error) = problem
            .validate_replay(&s, &TimeAccuracy::default())
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        // The bound reads the same motor table and encloses the schedule.
        let bound = problem.objective_bound(&s, BoundScope::Case, 5.).unwrap();
        assert!(bound.upper_bound >= s.objective - 1e-6, "{bound:?}");
        schedules.push(s);
    }
    // The same water at a less efficient motor costs more electricity.
    assert_eq!(schedules[0].unit_flow, schedules[1].unit_flow);
    assert!(schedules[1].unit_power[0][0] > schedules[0].unit_power[0][0] + 0.1);
    // Only the consumption term of the objective changes: -price · ΔP · dt.
    let case = motor_curve_case(TableCurve::new(vec![1., 20.], vec![0.9, 0.96]).unwrap());
    let change: f64 = (0..3)
        .map(|t| {
            -case.prices.at(case.grid[t]).unwrap()
                * (case.grid[t + 1] - case.grid[t])
                * (schedules[1].unit_power[0][t] - schedules[0].unit_power[0][t])
        })
        .sum();
    assert!((schedules[1].objective - schedules[0].objective - change).abs() < 1e-6);
}

#[test]
fn pump_motor_tables_are_validated_and_work_with_generation_exclusion() {
    // P η(P) falls near full input: a + 2bP < 0 at 20 MW.
    let falling = TableCurve::new(vec![1., 20.], vec![0.9, 0.01]).unwrap();
    assert!(SchedulingProblem::new(&motor_curve_case(falling)).is_err());
    let table = TableCurve::new(vec![1., 20.], vec![0.9, 0.96]).unwrap();
    let mut case = motor_curve_case(table.clone());
    case.system.units[0].electrical_efficiency = 1.05.into();
    assert!(SchedulingProblem::new(&case).is_err());
    // A table starting above p_min leaves part of the on-state range uncovered.
    let short = TableCurve::new(vec![2., 20.], vec![0.9, 0.96]).unwrap();
    assert!(SchedulingProblem::new(&motor_curve_case(short)).is_err());
    // A negative intercept is fine for a motor: P η(P) rises when a + 2bP > 0.
    let steep = TableCurve::new(vec![1., 20.], vec![0.02, 0.97]).unwrap();
    assert!(SchedulingProblem::new(&motor_curve_case(steep)).is_ok());

    // Reversible pumped storage with a motor table on the pump.
    let mut case = pumped_case();
    crate::free_units(&mut case);
    case.system.units[1].electrical_efficiency = TableCurve::new(vec![50., 65.], vec![0.95, 0.97])
        .unwrap()
        .into();
    let s = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 4.,
            ..Default::default()
        })
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert_eq!(s.commitment[0], vec![false, false, true, true]);
    assert_eq!(s.commitment[1], vec![true, true, false, false]);
    for t in 0..4 {
        assert!(!(s.commitment[0][t] && s.commitment[1][t]));
        assert!((s.storage[0][t] + s.storage[1][t] - 20e6).abs() < 1e-4);
    }
}

#[test]
fn a_constant_electrical_efficiency_equals_a_flat_curve_in_both_modes() {
    let solve = |case: &ScheduleCase| {
        let s = SchedulingProblem::new(case)
            .unwrap()
            .solve(&SolveOptions {
                time_limit: 4.,
                ..Default::default()
            })
            .unwrap();
        assert!(s.validation.feasible, "{:?}", s.validation);
        s
    };
    let flat = |a, b| TableCurve::new(vec![a, b], vec![0.93; 2]).unwrap();
    let mut constant = minimum_power_case(flat(5., 10.));
    let curve = solve(&constant);
    constant.system.units[0].electrical_efficiency = 0.93.into();
    let schedule = solve(&constant);
    assert!((schedule.objective - curve.objective).abs() < 1e-3);
    for (t, &q) in schedule.unit_flow[0].iter().enumerate() {
        let power = 0.93 * 0.9 * 0.00981 * q * 100.;
        assert!((schedule.unit_power[0][t] - power).abs() < 1e-6);
    }

    let mut constant = motor_curve_case(flat(1., 20.));
    let curve = solve(&constant);
    constant.system.units[0].electrical_efficiency = 0.93.into();
    let schedule = solve(&constant);
    assert!((schedule.objective - curve.objective).abs() < 1e-3);
}
