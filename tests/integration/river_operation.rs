use openshop::*;

fn case(transport: RiverTransport) -> ScheduleCase {
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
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
                history: Default::default(),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.0.into(),
            }],
            rivers: vec![River {
                passage: None,
                name: "Reach".into(),
                source: "Lake".into(),
                target: "Sea".into(),
                capacity: 20.,
                transport,
                allocation: 1.,
                inflow: 0.0.into(),
                water_value: 0.,
                history: openshop::History::steps(vec![-2., 0.], vec![0.]),
                gate: Bounds::new(0., 1.),
                minimum_flow: 0.,
                switching: Default::default(),
            }],
            ..Default::default()
        },
        vec![0., 1., 2.],
        vec![0.; 2],
    )
}
fn least_arrival(window: Window, flow: impl Into<LimitValue>) -> Vec<Limit> {
    vec![
        Limit::new("Least arrival", Quantity::arrival("Reach"))
            .window(window)
            .min(flow),
    ]
}
fn release() -> Limit {
    Limit::new("Release", Quantity::flow("Reach"))
}
/// A river that is dry or carries at least 4 m³/s.
fn dry_or_four() -> ScheduleCase {
    let mut case = case(RiverTransport::default());
    case.system.rivers[0].minimum_flow = 4.;
    case
}
fn change_cost(price: impl Into<Series>) -> Limit {
    Limit::new("Change", Quantity::flow("Reach"))
        .measure(Measure::Change)
        .equal(LimitValue::priced(0., price))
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
fn arrival_limits_continue_after_a_restart() {
    // A limit at every moment and a mean over a period that the restart cuts:
    // the executed part of the period counts through the recorded arrivals.
    for (window, flow) in [(Window::Always, 3.), (Window::Periods(vec![0., 2.]), 4.)] {
        let mut c = case(RiverTransport::Fixed { delay: 0.5 });
        c.system.rivers[0].history.values[0] = vec![4.];
        c.limits = least_arrival(window, flow - 1e-9);
        let u = controls(vec![0.2, 0.2]);
        let problem = SchedulingProblem::new(&c).unwrap();
        let full = problem.reconstruct(&u).unwrap();
        assert!(full.validation.feasible);
        let next = problem.restart_case(&full, 1.).unwrap();
        let continued = SchedulingProblem::new(&next).unwrap();
        let suffix = continued.reconstruct(&controls(vec![0.2])).unwrap();
        assert!(suffix.validation.feasible, "{:?}", suffix.validation);
        assert!((suffix.river_arrival_volume[0][0] - full.river_arrival_volume[0][1]).abs() < 1e-8);
        let less = continued.reconstruct(&controls(vec![0.1])).unwrap();
        assert!(!less.validation.feasible);
    }
}

#[test]
fn interval_minima_do_not_imply_an_instantaneous_minimum() {
    let mut c = case(RiverTransport::Fixed { delay: 0.5 });
    c.limits = least_arrival(Window::Intervals, 3.);
    let u = controls(vec![0.4, 0.]);
    let average = SchedulingProblem::new(&c).unwrap().reconstruct(&u).unwrap();
    assert!(average.validation.feasible, "{:?}", average.validation);
    for volume in &average.river_arrival_volume[0] {
        assert!((volume / 3600. - 4.).abs() < 1e-8);
    }
    c.limits = least_arrival(Window::Always, 3.);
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
    let periods = Window::Periods(vec![0., 0.75, 2.]);
    c.limits = least_arrival(periods.clone(), 3.);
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
    c.limits = least_arrival(periods, 2.5);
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
    c.limits = least_arrival(Window::Always, Series::steps(vec![0., 1.], vec![3., 8.]));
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
        c.limits = least_arrival(Window::Always, 3.);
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
    for periods in [
        vec![0., 2.1],
        vec![-3., 1.],
        vec![0., 1., 0.5, 2.],
        vec![0.],
    ] {
        let mut c = case(RiverTransport::default());
        c.limits = least_arrival(Window::Periods(periods), 3.);
        assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    }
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
        c.limits = vec![release().measure(Measure::Rate).min(-4.).max(2.)];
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
    c.system.rivers[0].history = History::steps(vec![-0.5, 0.], vec![10.]);
    let rate = Series::steps(vec![-1., 1.], vec![-2., -8.]);
    c.limits = vec![release().measure(Measure::Rate).min(rate)];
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
        c.limits = vec![change_cost(Series::steps(vec![0., 0.5], vec![2., 3.]))];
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
    c.limits = vec![change_cost(10.)];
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
    crate::set_limits(&mut c, vec![]);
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
    for limit in [release().measure(Measure::Rate).min(1.), change_cost(-1.)] {
        let mut c = case(RiverTransport::default());
        c.limits = vec![limit];
        assert!(matches!(SchedulingProblem::new(&c), Err(Error::Input(_))));
    }
}

#[test]
fn river_release_is_zero_or_inside_its_on_state_domain() {
    let c = dry_or_four();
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
    let mut c = dry_or_four();
    c.system.rivers[0].switching = Switching {
        startup_cost: 12.0.into(),
        shutdown_cost: Series::steps(vec![0., 1.], vec![7., 9.]),
        ..Default::default()
    };
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls(vec![0.2, 0.]))
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.objective - (-4. * 3600. - 12. - 9.)).abs() < 1e-8);
}

#[test]
fn river_commitment_is_searched_and_refinement_holds_the_selected_states() {
    let mut c = dry_or_four();
    c.system.rivers[0].switching = Switching {
        startup_cost: 12.0.into(),
        shutdown_cost: 7.0.into(),
        ..Default::default()
    };
    c.limits = vec![release().min(Series::steps(vec![0., 1.], vec![3., 0.]))];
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
    let mut c = dry_or_four();
    c.system.rivers[0].inflow = 2.0.into();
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
fn startup_cost_can_make_remaining_open_optimal() {
    let mut c = dry_or_four();
    c.system.reservoirs[0].water_value = 0.0001;
    c.system.rivers[0].history = History::steps(vec![-1., 0.], vec![4.]);
    c.system.rivers[0].switching.startup_cost = 10.0.into();
    c.limits = vec![release().min(Series::steps(vec![0., 1.], vec![0., 4.]))];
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
fn river_states_need_a_smallest_flow_that_agrees_with_the_past() {
    let error = |c: &ScheduleCase| matches!(SchedulingProblem::new(c), Err(Error::Input(_)));
    for flow in [-1., 21.] {
        let mut c = dry_or_four();
        c.system.rivers[0].minimum_flow = flow;
        assert!(error(&c));
    }
    // Without a smallest flow, a river neither starts nor stops.
    let mut c = case(RiverTransport::default());
    c.system.rivers[0].switching.startup_cost = 1.0.into();
    assert!(error(&c));
    c = case(RiverTransport::default());
    c.limits = vec![Limit::new("Wet", Quantity::running("Reach")).equal(1.)];
    assert!(error(&c));
    c = dry_or_four();
    c.system.rivers[0].history = History::steps(vec![-1., 0.], vec![2.]);
    assert!(error(&c));
    // Without a history no water was released, so the river was dry.
    c.system.rivers[0].history = History::default();
    c.system.rivers[0].switching.startup_cost = 5.0.into();
    let plan = SchedulingProblem::new(&c).unwrap();
    let plan = plan.reconstruct(&controls(vec![0.2, 0.2])).unwrap();
    assert!((plan.objective - (-2. * 4. * 3600. - 5.)).abs() < 1e-8);
}

/// A river must carry water for two hours after a start and stay dry for one
/// and a half hours after a stop. Its state before the start counts.
#[test]
fn a_river_keeps_each_state_for_its_least_time() {
    let mut c = dry_or_four();
    c.grid = vec![0., 1., 2., 3., 4.];
    c.system.rivers[0].switching = Switching {
        minimum_up_time: 2.,
        minimum_down_time: 1.5,
        ..Default::default()
    };
    // Running for the last hour before the start.
    c.system.rivers[0].history = History::steps(vec![-3., -1., 0.], vec![0., 5.]);
    let feasible = |c: &ScheduleCase, on: [u8; 4]| {
        let plan = on.map(|on| 0.2 * f64::from(on)).to_vec();
        let problem = SchedulingProblem::new(c).unwrap();
        problem
            .reconstruct(&controls(plan))
            .unwrap()
            .validation
            .feasible
    };
    for bits in 0..16_u8 {
        let on = [0, 1, 2, 3].map(|t| bits >> t & 1);
        let (mut state, mut changed, mut allowed) = (1, -1., true);
        for (t, &next) in on.iter().enumerate() {
            if next != state {
                let least = if state == 1 { 2. } else { 1.5 };
                allowed &= t as f64 - changed >= least;
                (state, changed) = (next, t as f64);
            }
        }
        assert_eq!(feasible(&c, on), allowed, "{on:?}");
    }
    // Water is worth keeping, so the search stops the river as soon as it may.
    // It must run in the last hour, and therefore may not stop at 3 h.
    c.limits =
        vec![Limit::new("Wet", Quantity::running("Reach")).min(Series::steps(vec![3.], vec![1.]))];
    let options = SolveOptions::default();
    let mut problem = SchedulingProblem::new(&c).unwrap();
    let result = problem.solve_with_gap(&options, 1e-3).unwrap().schedule;
    for (q, wanted) in result.river_release[0].iter().zip([4., 0., 0., 4.]) {
        assert!((q - wanted).abs() < 1e-3, "{:?}", result.river_release);
    }
    let next = problem.restart_case(&result, 2.).unwrap();
    assert!(
        !SchedulingProblem::new(&next)
            .unwrap()
            .reconstruct(&controls(vec![0., 0.]))
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn a_limit_holds_or_costs_from_its_first_time() {
    // At least 5 m³/s, which costs 0.1 per missing m³ from 1 h on.
    let mut c = case(RiverTransport::Fixed { delay: 0.5 });
    c.limits = vec![
        release().min(Series::steps(vec![0., 1.], vec![5., 0.])),
        Limit::new("Later release", Quantity::flow("Reach"))
            .min(LimitValue::priced(Series::steps(vec![1.], vec![5.]), 0.1)),
    ];
    let problem = SchedulingProblem::new(&c).unwrap();
    let schedule = problem.reconstruct(&controls(vec![0.25, 0.2])).unwrap();
    assert!(schedule.validation.feasible);
    let parts = problem.objective_components(&schedule).unwrap();
    assert!((parts.limit_cost - 360.).abs() < 1e-8);
    assert_eq!(schedule.limits[1].windows, vec![[0., 1.], [1., 2.]]);
    let deviations = &schedule.limits[1].deviations;
    assert!(deviations[0] == 0. && (deviations[1] + 1.).abs() < 1e-9);
    let short = problem.reconstruct(&controls(vec![0.2, 0.2])).unwrap();
    assert!(!short.validation.feasible);
}

#[test]
fn release_history_reconstructs_arrival_jumps_inside_a_control_interval() {
    let mut c = case(RiverTransport::Fixed { delay: 0.25 });
    c.system.rivers[0].history.values[0] = vec![4.];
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
    crate::set_inflow(&mut c, "Lake", vec![(900. + 5e-12) / 3600., 0.]);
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
    c.prices = Series::on_grid(&c.grid, vec![100., 25.]);
    crate::set_inflow(&mut c, "Lake", vec![1., 3.]);
    c.system.rivers[0].history.values[0] = vec![4.];
    c.limits = least_arrival(Window::Intervals, 3.);
    let exact = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls(vec![0.2, 0.2]))
        .unwrap();
    let grid = vec![0., 0.25, 1., 1.75, 2.];
    let refined = c.with_grid(grid.clone()).unwrap();
    assert_eq!(refined.prices, c.prices);
    assert_eq!(
        refined.limits[0].window,
        Some(Window::Periods(c.grid.clone()))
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

#[test]
fn a_rolling_mean_of_arrivals_sees_waves_between_control_times() {
    // The release of 8 m³/s during the first hour arrives from 0.25 to 1.25 h.
    // Only half an hour ending within that time has a mean of 8 m³/s.
    let mut c = case(RiverTransport::Fixed { delay: 0.25 });
    c.grid = vec![0., 1., 2., 3.];
    let most = |flow: f64| {
        vec![
            Limit::new("Arrivals", Quantity::arrival("Reach"))
                .window(Window::Rolling(0.5))
                .max(flow),
        ]
    };
    let feasible = |c: &ScheduleCase, openings: Vec<f64>| {
        let problem = SchedulingProblem::new(c).unwrap();
        problem
            .reconstruct(&controls(openings))
            .unwrap()
            .validation
            .feasible
    };
    c.limits = most(8.);
    // The half hour before the start is needed.
    assert!(SchedulingProblem::new(&c).is_err());
    c.limits[0].history = History::steps(vec![-1., 0.], vec![0.]);
    assert!(feasible(&c, vec![0.4, 0., 0.]));
    assert!(!feasible(&c, vec![0.41, 0., 0.]));
    // A pulse of 0.25 h at the end of the first hour fills half the window.
    c.grid = vec![0., 0.75, 1., 3.];
    c.limits[0].max = Some(4.0.into());
    assert!(feasible(&c, vec![0., 0.4, 0.]));
    assert!(!feasible(&c, vec![0., 0.41, 0.]));
    // After a restart at 1 h, that pulse still lies in the window.
    let problem = SchedulingProblem::new(&c).unwrap();
    let full = problem.reconstruct(&controls(vec![0., 0.4, 0.])).unwrap();
    let next = problem.restart_case(&full, 1.).unwrap();
    assert!(feasible(&next, vec![0.]));
    assert!(!feasible(&next, vec![0.05]));
}

#[test]
fn costs_of_a_finer_replay_ignore_limits_whose_windows_follow_its_grid() {
    let mut c = case(RiverTransport::Fixed { delay: 0.25 });
    c.limits = vec![
        Limit::new("Rolling", Quantity::arrival("Reach"))
            .window(Window::Rolling(0.5))
            .max(20.),
        release().max(LimitValue::priced(0., 0.01)),
    ];
    c.limits[0].history = History::steps(vec![-1., 0.], vec![0.]);
    let problem = SchedulingProblem::new(&c).unwrap();
    let schedule = problem.reconstruct(&controls(vec![0.25, 0.1])).unwrap();
    let (fine, _) = problem
        .validate_replay(&schedule, &TimeAccuracy::default())
        .unwrap();
    for schedule in [&schedule, &fine] {
        let parts = problem.objective_components(schedule).unwrap();
        assert!((parts.limit_cost - 0.01 * 3600. * 7.).abs() < 1e-8);
        assert!((parts.total() - schedule.objective).abs() < 1e-6);
    }
}
