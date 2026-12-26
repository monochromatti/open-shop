use openshop::*;

fn case(transport: RiverTransport) -> ScheduleCase {
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                name: "Lake".into(),
                storage: Bounds::new(0., 1e6),
                initial_storage: 5e5,
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 0.,
                    curvature: 0.,
                },
                water_value: 1.,
                operation: Default::default(),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
            rivers: vec![River {
                passage: None,
                name: "Reach".into(),
                source: "Lake".into(),
                target: "Sea".into(),
                capacity: 20.,
                transport,
                allocation: 1.,
                inflow: 0.,
                water_value: 0.,
                history: openshop::History::steps(vec![-2., 0.], vec![0.]),
                gate: Bounds::new(0., 1.),
                operation: RiverOperation {
                    minimum_arrival: 3.,
                    ..Default::default()
                },
            }],
            ..Default::default()
        },
        vec![0., 1., 2.],
        vec![0.; 2],
    )
}

fn controls(opening: Vec<f64>) -> Controls {
    Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![],
        unit_flow: vec![],
        river_opening: vec![opening],
        tunnel_opening: vec![],
    }
}

#[test]
fn instantaneous_arrivals_preserve_fixed_delay_jumps_and_distributed_waves() {
    let fixed = RiverTransport::Fixed { delay: 0.25 };
    for (time, side, expected) in [
        (0.25, TimeSide::Left, 0.),
        (0.25, TimeSide::Right, 10.),
        (1.25, TimeSide::Left, 10.),
        (1.25, TimeSide::Right, 0.),
    ] {
        assert_eq!(
            fixed.arrival_rate((0., 1.), 10., time, side).unwrap(),
            expected
        );
    }
    let distributed = RiverTransport::Distributed {
        curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
    };
    for (time, expected) in [(0., 0.), (0.5, 5.), (1., 10.), (1.5, 5.), (2., 0.)] {
        for side in [TimeSide::Left, TimeSide::Right] {
            assert!(
                (distributed.arrival_rate((0., 1.), 10., time, side).unwrap() - expected).abs()
                    < 1e-12
            );
        }
    }
    assert!(
        distributed
            .arrival_rate((0., 1.), -1., 0.5, TimeSide::Right)
            .is_err()
    );
    assert!(
        distributed
            .arrival_rate((0., 1.), 1., f64::NAN, TimeSide::Right)
            .is_err()
    );
}

#[test]
fn pointwise_arrival_can_restart_inside_an_unused_average_window() {
    let mut c = case(RiverTransport::Fixed { delay: 0.5 });
    c.system.rivers[0].history.values[0] = vec![4.];
    c.system.rivers[0].operation.arrival_window_grid = vec![0., 2.];
    let u = controls(vec![0.2, 0.2]);
    let averaged = SchedulingProblem::new(&c).unwrap();
    let full = averaged.reconstruct(&u).unwrap();
    assert!(full.validation.feasible);
    assert!(averaged.restart_case(&full, 1.).is_err());

    c.system.rivers[0].operation.arrival_policy = ArrivalPolicy::Pointwise;
    let pointwise = SchedulingProblem::new(&c).unwrap();
    let full = pointwise.reconstruct(&u).unwrap();
    assert!(full.validation.feasible);
    let next = pointwise.restart_case(&full, 1.).unwrap();
    let suffix = SchedulingProblem::new(&next)
        .unwrap()
        .reconstruct(&controls(vec![0.2]))
        .unwrap();
    assert!(suffix.validation.feasible);
    assert!((suffix.river_arrival_volume[0][0] - full.river_arrival_volume[0][1]).abs() < 1e-8);
}

#[test]
fn interval_minima_do_not_imply_an_instantaneous_minimum() {
    let mut c = case(RiverTransport::Fixed { delay: 0.5 });
    let u = controls(vec![0.4, 0.]);
    let average = SchedulingProblem::new(&c).unwrap().reconstruct(&u).unwrap();
    assert!(average.validation.feasible, "{:?}", average.validation);
    for volume in &average.river_arrival_volume[0] {
        assert!((volume / 3600. - 4.).abs() < 1e-8);
    }
    c.system.rivers[0].operation.arrival_policy = ArrivalPolicy::Pointwise;
    assert!(
        !SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&u)
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn arrival_windows_integrate_the_wave_instead_of_rebinning_control_means() {
    let mut c = case(RiverTransport::Fixed { delay: 0.5 });
    c.system.rivers[0].operation.arrival_window_grid = vec![0., 0.75, 2.];
    let u = controls(vec![0.4, 0.]);
    // The first window contains 0.25 h at 8 m³/s: its mean is 8/3,
    // although the first full control interval has a mean of 4 m³/s.
    assert!(
        !SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&u)
            .unwrap()
            .validation
            .feasible
    );
    c.system.rivers[0].operation.minimum_arrival = 2.5;
    assert!(
        SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&u)
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn both_sides_of_a_requirement_change_use_their_own_minimum() {
    let mut c = case(RiverTransport::Fixed { delay: 0. });
    c.system.rivers[0].operation.arrival_policy = ArrivalPolicy::Pointwise;
    c.operations.push(OperationalSeries {
        object: Object::River("Reach".into()),
        attribute: Attribute::MinArrival,
        times: vec![0., 1.],
        values: vec![3., 8.],
    });
    let schedule = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls(vec![0.15, 0.4]))
        .unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    assert!(
        !SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&controls(vec![0.15, 0.3]))
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn optimized_pointwise_minima_include_history_and_flow_dependent_delay_blends() {
    for transport in [
        RiverTransport::Fixed { delay: 0.5 },
        RiverTransport::Distributed {
            curves: vec![
                DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap(),
                DelayCurve::new(20., vec![0., 0.5], vec![1.]).unwrap(),
            ],
        },
    ] {
        let mut c = case(transport);
        c.system.rivers[0].history.values = vec![vec![3.]];
        c.system.rivers[0].operation.arrival_policy = ArrivalPolicy::Pointwise;
        let mut p = SchedulingProblem::new(&c).unwrap();
        let result = p
            .solve(&SolveOptions {
                time_limit: 5.,
                ..Default::default()
            })
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        let r = &c.system.rivers[0];
        for j in 0..=200 {
            let time = 2. * j as f64 / 200.;
            let side = if j == 200 {
                TimeSide::Left
            } else {
                TimeSide::Right
            };
            let mut rate = r.transport.arrival_rate((-2., 0.), 3., time, side).unwrap();
            for t in 0..2 {
                rate += r
                    .transport
                    .arrival_rate(
                        (c.grid[t], c.grid[t + 1]),
                        result.river_release[0][t],
                        time,
                        side,
                    )
                    .unwrap();
            }
            assert!(rate >= 3. - 2e-6, "arrival {rate} at {time}");
        }
    }
}

#[test]
fn invalid_arrival_inputs_are_rejected_before_optimization() {
    for grid in [
        vec![0.1, 2.],
        vec![0., 2.1],
        vec![0., 1., 0.5, 2.],
        vec![0.],
    ] {
        let mut c = case(RiverTransport::default());
        c.system.rivers[0].operation.arrival_window_grid = grid;
        assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    }
    let mut c = case(RiverTransport::default());
    c.system.rivers[0].operation.minimum_arrival = -1.;
    assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
}

#[test]
fn release_ramps_use_unequal_interval_midpoints_and_the_declared_history_window() {
    for full_hour in [true, false] {
        let mut c = case(RiverTransport::default());
        c.grid = vec![0., 1., 3.];
        let r = &mut c.system.rivers[0];
        // Half an hour is known, or the previous interval lasted that long.
        r.history = if full_hour {
            c.previous_interval_hours = Some(0.5);
            History::steps(vec![-1., -0.5, 0.], vec![0., 10.])
        } else {
            History::steps(vec![-0.5, 0.], vec![10.])
        };
        r.operation = RiverOperation {
            flow_ramp: RampRates {
                up: Some(2.),
                down: Some(4.),
            },
            ..Default::default()
        };
        let result = SchedulingProblem::new(&c)
            .unwrap()
            .solve(&SolveOptions {
                time_limit: 5.,
                ..Default::default()
            })
            .unwrap();
        assert!(result.validation.feasible, "{:?}", result.validation);
        assert!((result.river_release[0][0] - 7.).abs() < 1e-5);
        assert!((result.river_release[0][1] - 1.).abs() < 1e-5);
    }
}

#[test]
fn changing_river_ramp_rates_are_integrated_between_observation_midpoints() {
    let mut c = case(RiverTransport::default());
    c.grid = vec![0., 1., 3.];
    c.system.rivers[0].operation = Default::default();
    c.system.rivers[0].history = History::steps(vec![-0.5, 0.], vec![10.]);
    c.operations.push(OperationalSeries {
        object: Object::River("Reach".into()),
        attribute: Attribute::FlowRampDown,
        times: vec![-1., 1.],
        values: vec![2., 8.],
    });
    let p = SchedulingProblem::new(&c).unwrap();
    let result = p.reconstruct(&controls(vec![8.5 / 20., 0.])).unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let invalid = p.reconstruct(&controls(vec![8.4 / 20., 0.])).unwrap();
    assert!(!invalid.validation.feasible);
}

#[test]
fn river_change_cost_is_total_variation_without_duration_weights() {
    for history in [true, false] {
        let mut c = case(RiverTransport::default());
        c.grid = vec![0., 0.5, 2.];
        let r = &mut c.system.rivers[0];
        r.history = match history {
            true => History::steps(vec![-1., 0.], vec![5.]),
            false => History::default(),
        };
        r.operation = RiverOperation {
            flow_change_cost: 2.,
            ..Default::default()
        };
        c.operations.push(OperationalSeries {
            object: Object::River("Reach".into()),
            attribute: Attribute::FlowChangeCost,
            times: vec![0.5],
            values: vec![3.],
        });
        let physical = SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&controls(vec![0.4, 0.1]))
            .unwrap();
        let water_value = -3600. * (8. * 0.5 + 2. * 1.5);
        let cost = if history { 2. * 3. + 3. * 6. } else { 3. * 6. };
        assert!(physical.validation.feasible, "{:?}", physical.validation);
        assert!((physical.objective - (water_value - cost)).abs() < 1e-8);
    }
}

#[test]
fn high_variation_cost_makes_steady_release_preferable_to_depleting_it() {
    let mut c = case(RiverTransport::default());
    c.system.reservoirs[0].water_value = 0.0001;
    c.system.rivers[0].history = History::steps(vec![-1., 0.], vec![8.]);
    c.system.rivers[0].operation = RiverOperation {
        flow_change_cost: 10.,
        ..Default::default()
    };
    let result = SchedulingProblem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!(
        result.river_release[0]
            .iter()
            .all(|q| (q - 8.).abs() < 1e-5)
    );
    assert!((result.objective + 5.76).abs() < 1e-5);
    c.system.rivers[0].operation.flow_change_cost = 0.;
    let without = SchedulingProblem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(without.validation.feasible, "{:?}", without.validation);
    assert!(without.river_release[0].iter().all(|q| q.abs() < 1e-5));
}

#[test]
fn invalid_release_history_and_ramp_data_return_input_errors() {
    let mut c = case(RiverTransport::default());
    for history in [
        History {
            times: vec![],
            values: vec![vec![0.]],
        },
        History::steps(vec![-1., -0.5], vec![1.]),
        History::steps(vec![-1., 0.], vec![-1.]),
        History::line(vec![-1., 0.], &[2., -1.]),
    ] {
        c.system.rivers[0].history = history;
        assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    }
    let mut c = case(RiverTransport::default());
    c.previous_interval_hours = Some(0.);
    assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    for op in [
        RiverOperation {
            flow_ramp: RampRates {
                down: Some(-1.),
                up: None,
            },
            ..Default::default()
        },
        RiverOperation {
            flow_change_cost: -1.,
            ..Default::default()
        },
    ] {
        let mut c = case(RiverTransport::default());
        c.system.rivers[0].operation = op;
        assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    }
}

#[test]
fn river_release_is_zero_or_inside_its_on_state_domain() {
    let mut c = case(RiverTransport::default());
    c.system.rivers[0].operation = RiverOperation {
        minimum_on_flow: Some(4.),
        ..Default::default()
    };
    let p = SchedulingProblem::new(&c).unwrap();
    for rates in [vec![0., 4.], vec![20., 0.]] {
        let s = p
            .reconstruct(&controls(rates.iter().map(|q| q / 20.).collect()))
            .unwrap();
        assert!(s.validation.feasible, "{:?}", s.validation);
    }
    for q in [0.1, 2., 3.9] {
        assert!(
            !p.reconstruct(&controls(vec![q / 20., 0.]))
                .unwrap()
                .validation
                .feasible
        );
    }
}

#[test]
fn river_transitions_charge_time_dependent_start_and_stop_costs() {
    let mut c = case(RiverTransport::default());
    c.system.rivers[0].operation = RiverOperation {
        minimum_on_flow: Some(4.),
        startup_cost: 12.,
        shutdown_cost: 7.,
        ..Default::default()
    };
    c.operations.push(OperationalSeries {
        object: Object::River("Reach".into()),
        attribute: Attribute::ShutdownCost,
        times: vec![1.],
        values: vec![9.],
    });
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls(vec![0.2, 0.]))
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.objective - (-4. * 3600. - 12. - 9.)).abs() < 1e-8);
}

#[test]
fn river_commitment_is_searched_and_refinement_holds_the_selected_states() {
    let mut c = case(RiverTransport::default());
    c.system.rivers[0].operation = RiverOperation {
        minimum_on_flow: Some(4.),
        startup_cost: 12.,
        shutdown_cost: 7.,
        ..Default::default()
    };
    c.operations.push(OperationalSeries {
        object: Object::River("Reach".into()),
        attribute: Attribute::MinRelease,
        times: vec![0., 1.],
        values: vec![3., 0.],
    });
    let mut p = SchedulingProblem::new(&c).unwrap();
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let solved = p.solve(&options).unwrap();
    let refined = p.refine(&controls(vec![0.4, 0.]), &options).unwrap();
    for s in [solved, refined] {
        assert!(s.validation.feasible, "{:?}", s.validation);
        assert!((s.river_release[0][0] - 4.).abs() < 1e-5);
        assert!(s.river_release[0][1].abs() < 1e-6);
        assert!((s.objective + 14419.).abs() < 0.01);
    }
}

#[test]
fn natural_inflow_cannot_be_erased_by_an_off_river_state() {
    let mut c = case(RiverTransport::default());
    c.system.rivers[0].inflow = 2.;
    c.system.rivers[0].operation = RiverOperation {
        minimum_on_flow: Some(4.),
        ..Default::default()
    };
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    for t in 0..2 {
        assert!((s.river_release[0][t] - 4.).abs() < 1e-5);
        assert!((s.river_withdrawal[0][t] - 2.).abs() < 1e-5);
    }
}

#[test]
fn river_startup_cost_can_make_remaining_open_optimal() {
    let mut c = case(RiverTransport::default());
    c.system.reservoirs[0].water_value = 0.0001;
    c.system.rivers[0].history = History::steps(vec![-1., 0.], vec![4.]);
    c.system.rivers[0].operation = RiverOperation {
        minimum_on_flow: Some(4.),
        startup_cost: 10.,
        ..Default::default()
    };
    c.operations.push(OperationalSeries {
        object: Object::River("Reach".into()),
        attribute: Attribute::MinRelease,
        times: vec![0., 1.],
        values: vec![0., 4.],
    });
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.river_release[0].iter().all(|q| (q - 4.).abs() < 1e-5));
    assert!((s.objective + 2.88).abs() < 1e-5);
}

#[test]
fn river_flow_commitment_requires_a_separated_domain_and_known_initial_state() {
    for operation in [
        RiverOperation {
            minimum_on_flow: Some(0.),
            ..Default::default()
        },
        RiverOperation {
            minimum_on_flow: Some(21.),
            ..Default::default()
        },
        RiverOperation {
            startup_cost: 1.,
            ..Default::default()
        },
    ] {
        let mut c = case(RiverTransport::default());
        c.system.rivers[0].operation = operation;
        assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    }
    let mut c = case(RiverTransport::default());
    c.system.rivers[0].operation.minimum_on_flow = Some(4.);
    c.system.rivers[0].history = History::steps(vec![-1., 0.], vec![2.]);
    assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    c.system.rivers[0].history = History::default();
    assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
}

#[test]
fn release_penalty_settings_follow_series_boundaries_and_replay_cost() {
    let mut c = case(RiverTransport::Fixed { delay: 0.5 });
    c.system.rivers[0].operation.minimum_arrival = 0.;
    c.operations = vec![
        OperationalSeries {
            object: Object::River("Reach".into()),
            attribute: Attribute::MinRelease,
            times: vec![0.],
            values: vec![5.],
        },
        OperationalSeries {
            object: Object::River("Reach".into()),
            attribute: Attribute::ReleasePenalty,
            times: vec![1.],
            values: vec![0.1],
        },
    ];
    let problem = SchedulingProblem::new(&c).unwrap();
    let settings = problem.penalty_settings();
    assert_eq!(
        settings.releases[0].coefficient_origin,
        PenaltyOrigin::DefaultZero
    );
    assert_eq!(settings.releases[0].max_shortfall, 0.);
    let priced = &settings.releases[1];
    assert_eq!(priced.minimum_origin, PenaltyOrigin::OperatingSeries);
    assert_eq!(priced.coefficient_origin, PenaltyOrigin::OperatingSeries);
    assert_eq!(priced.max_shortfall, 5.);
    let schedule = problem.reconstruct(&controls(vec![0.25, 0.2])).unwrap();
    assert!(schedule.validation.feasible);
    let parts = problem.objective_components(&schedule).unwrap();
    assert!((parts.release_penalty_cost - priced.coefficient * priced.cost_factor).abs() < 1e-8);
}

#[test]
fn release_history_reconstructs_arrival_jumps_inside_a_control_interval() {
    let mut c = case(RiverTransport::Fixed { delay: 0.25 });
    c.system.rivers[0].history.values[0] = vec![4.];
    c.system.rivers[0].operation.minimum_arrival = 0.;
    let p = SchedulingProblem::new(&c).unwrap();
    let schedule = p.reconstruct(&controls(vec![0.25, 0.5])).unwrap();
    let releases = p.river_release_history(&schedule, "Reach").unwrap();
    assert_eq!(releases.release(), [4., 5., 10.]);
    assert_eq!(releases.arrival_rate(0.25, TimeSide::Left).unwrap(), 4.);
    assert_eq!(releases.arrival_rate(0.25, TimeSide::Right).unwrap(), 5.);
    let minimum = releases.minimum_arrival(0.25, 1.25).unwrap();
    assert_eq!(minimum.rate, 5.);
    assert_eq!(minimum.time, 0.25);
}

#[test]
fn restart_keeps_a_forebay_at_its_closed_storage_limit() {
    let mut c = case(RiverTransport::Fixed { delay: 0. });
    let reservoir = &mut c.system.reservoirs[0];
    reservoir.storage.max = 1000.;
    reservoir.initial_storage = 100.;
    c.system.rivers[0].operation.minimum_arrival = 0.;
    c.inflows
        .insert("Lake".into(), vec![(900. + 5e-12) / 3600., 0.]);
    let problem = SchedulingProblem::new(&c).unwrap();
    let schedule = problem.reconstruct(&controls(vec![0., 0.])).unwrap();
    assert!(schedule.validation.feasible);
    let next = problem.restart_case(&schedule, 1.).unwrap();
    let suffix = SchedulingProblem::new(&next)
        .unwrap()
        .reconstruct(&controls(vec![0.]))
        .unwrap();
    assert!(suffix.validation.feasible);
    assert!((suffix.storage[0][0] - 1000.).abs() < 1e-10);
}

#[test]
fn refining_decisions_preserves_existing_arrival_windows() {
    let mut c = case(RiverTransport::Fixed { delay: 0.5 });
    c.prices = vec![100., 25.];
    c.inflows.insert("Lake".into(), vec![1., 3.]);
    c.system.rivers[0].history.values[0] = vec![4.];
    let exact = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls(vec![0.2, 0.2]))
        .unwrap();
    let grid = vec![0., 0.25, 1., 1.75, 2.];
    let refined = c.with_grid(grid.clone()).unwrap();
    assert_eq!(refined.prices, [100., 100., 25., 25.]);
    assert_eq!(refined.inflows["Lake"], [1., 1., 3., 3.]);
    assert_eq!(
        refined.system.rivers[0].operation.arrival_window_grid,
        c.grid
    );
    let controls = exact.controls().unwrap().on_grid(&c.grid, &grid).unwrap();
    let replay = SchedulingProblem::new(&refined)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(replay.validation.feasible);
    assert!(
        (exact.river_arrival_volume[0].iter().sum::<f64>()
            - replay.river_arrival_volume[0].iter().sum::<f64>())
        .abs()
            < 1e-8
    );
    assert!(c.with_grid(vec![0., 0.25, 2.]).is_err());
}
