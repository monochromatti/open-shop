use crate::support::*;
use straum::*;
fn response() -> RiverTransport {
    RiverTransport::Distributed {
        curves: vec![
            DelayCurve::new(0., vec![0., 0.4, 1.2], vec![0.2, 0.8]).unwrap(),
            DelayCurve::new(40., vec![0., 0.2, 0.8], vec![0.6, 0.4]).unwrap(),
        ],
    }
}
#[test]
fn release_volume_partitions_into_arrivals_and_transit_on_unequal_grids() {
    for transport in [RiverTransport::Fixed { delay: 0.3 }, response()] {
        for q in [0., 3., 17., 40.] {
            for release in [(-0.8, -0.1), (0., 0.01), (0.7, 1.9)] {
                let end = 1.1;
                let grid = [-2., -0.65, 0., 0.07, 0.83, end];
                let arrived: f64 = grid
                    .windows(2)
                    .map(|w| transport.arrival_volume(release, q, (w[0], w[1])).unwrap())
                    .sum();
                let transit = transport.remaining_volume(release, q, end).unwrap();
                let released = (release.1.min(end) - release.0).max(0.) * q * 3600.;
                assert!(
                    (arrived + transit - released).abs() < 1e-8,
                    "{arrived} + {transit} != {released}"
                );
            }
        }
    }
}
#[test]
fn narrow_releases_and_small_late_tails_do_not_lose_volume_to_cancellation() {
    let transport = RiverTransport::Distributed {
        curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
    };
    let tiny = transport
        .arrival_volume((0., 1e-12), 1., (0., 1e-6))
        .unwrap();
    assert!((tiny / (3600. * 1e-12 * (1e-6 - 0.5e-12)) - 1.).abs() < 1e-9);
    let tail = transport.remaining_volume((0., 1.), 1., 2. - 1e-7).unwrap();
    assert!((tail / (1800. * 1e-14) - 1.).abs() < 2e-8, "tail {tail}");
    assert!(
        transport
            .arrival_volume((0., 1.), 1., (100., 101.))
            .unwrap()
            == 0.
    );
}
fn reach(name: &str, source: &str, target: &str, transport: RiverTransport) -> River {
    River {
        transport,
        ..river(name, source, target, 40.)
    }
}
fn network(cells: usize) -> ScheduleCase {
    let mut left = reach("Left", "Join", "Merge", response());
    left.allocation = 0.3;
    let mut right = reach(
        "Right",
        "Join",
        "Merge",
        RiverTransport::Fixed { delay: 0.17 },
    );
    right.allocation = 0.7;
    let rivers = vec![
        reach("Inlet", "Lake", "Join", response()),
        left,
        right,
        reach("Outlet", "Merge", "Sea", response()),
    ];
    let grid = vec![0., 0.5, 1.5, 3.];
    ScheduleCase {
        transport_substeps: cells,
        limits: vec![
            Limit::new("Inlet release", Quantity::flow("Inlet"))
                .equal(Series::steps(vec![0., 0.5, 1.5], vec![20., 0., 10.])),
        ],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![lake("Lake", flat(100.))],
                boundaries: vec![sea(0.)],
                rivers,
                ..Default::default()
            },
            grid,
            vec![0.; 3],
        )
    }
}
/// The only releases that `network` permits.
fn prescribed_releases() -> Controls {
    Controls {
        river_withdrawal: vec![vec![20., 0., 10.], vec![0.; 3], vec![0.; 3], vec![0.; 3]],
        ..Default::default()
    }
}
#[test]
fn income_adds_up_when_only_the_river_transport_is_refined() {
    // Releases arrive at whole hours, so finer transport needs no other steps.
    let mut case = network(1);
    case.grid = vec![0., 1., 2., 3.];
    let hours = vec![0., 1., 2.];
    case.limits[0] = Limit::new("Inlet release", Quantity::flow("Inlet"))
        .equal(Series::steps(hours.clone(), vec![20., 0., 10.]));
    for river in &mut case.system.rivers {
        river.transport = RiverTransport::Distributed {
            curves: vec![
                DelayCurve::new(0., hours.clone(), vec![0.2, 0.8]).unwrap(),
                DelayCurve::new(40., hours.clone(), vec![0.8, 0.2]).unwrap(),
            ],
        };
    }
    let arrivals = Quantity::Flow {
        through: vec![],
        arriving: vec!["Outlet".into()],
        inflow: Series::default(),
    };
    case.limits
        .push(Limit::new("Arrival", arrivals).min(LimitValue::priced(12., 0.01)));
    let problem = Problem::new(&case).unwrap();
    let mut options = SolveOptions::default();
    options.time_accuracy.absolute_storage = 500.;
    let schedule = problem.refine(&prescribed_releases(), &options).unwrap();
    assert_eq!(schedule.grid, case.grid);
    assert!(schedule.time.transport_substeps() > 1);
    let parts = problem.objective_components(&schedule).unwrap();
    assert!((parts.total() - schedule.objective).abs() < 1e-6);
}
fn unaveraged_step(pond_storage: f64) -> (ScheduleCase, Controls) {
    let reservoir = |name: &str, initial_storage, capacity, elevation| Reservoir {
        initial_storage,
        storage: Bounds::new(0., capacity),
        ..lake(name, flat(elevation))
    };
    let lens = || RiverTransport::Distributed {
        curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
    };
    let mut upper = Plant::new("Upper", "Lake", "Sea");
    upper.discharge_river = Some("Inlet".into());
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![
                reservoir("Lake", 1e6, 2e6, 100.),
                reservoir("Pond", pond_storage, 2000., 60.),
            ],
            boundaries: vec![sea(20.)],
            plants: vec![upper, Plant::new("Lower", "Pond", "Sea")],
            units: [("Upper", 6.), ("Lower", 1.)]
                .into_iter()
                .map(|(name, q)| {
                    Unit::new(
                        name,
                        name,
                        Bounds::new(q, q),
                        Bounds::new(0., 50.),
                        Bounds::new(10., 200.),
                        Efficiency::constant(0.9),
                    )
                })
                .collect(),
            rivers: vec![
                reach("Inlet", "Outfall", "Merge", lens()),
                reach("Tail", "Merge", "Pond", lens()),
            ],
            ..Default::default()
        },
        vec![0., 1.],
        vec![100.],
    );
    free_units(&mut case);
    prescribe(&mut case, "Upper", vec![true]);
    prescribe(&mut case, "Lower", vec![true]);
    let controls = Controls {
        unit_flow: vec![vec![6.], vec![1.]],
        commitment: vec![vec![true]; 2],
        river_withdrawal: vec![vec![0.]; 2],
        ..Default::default()
    };
    (case, controls)
}

#[test]
fn exact_transport_checks_the_cubic_storage_minimum_between_samples() {
    let (case, controls) = unaveraged_step(1370.);
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.reconstruct(&controls).unwrap();
    // The two uniform kernels give arrival 3t² m³/s in the first hour.
    // V(t) = 1370 + 3600(t³-t), so the endpoints and midpoint
    // are legal, but the minimum at 1/sqrt(3) is below zero.
    assert!((schedule.storage[1].last().unwrap() - 1370.).abs() < 1e-8);
    assert!((schedule.river_arrival_volume[1].iter().sum::<f64>() - 3600.).abs() < 1e-8);
    assert!((schedule.river_storage[0].last().unwrap() - 10800.).abs() < 1e-8);
    assert!((schedule.river_storage[1].last().unwrap() - 7200.).abs() < 1e-8);
    let minimum = 1370. - 2400. / 3_f64.sqrt();
    assert!(!schedule.validation.feasible);
    assert!((schedule.validation.operating_limits + minimum / 2000.).abs() < 1e-9);
}

#[test]
fn exact_transport_checks_release_capacity_between_mean_observations() {
    let (mut case, controls) = unaveraged_step(1400.);
    case.system.rivers[1].capacity = 4.;
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.reconstruct(&controls).unwrap();
    // The outlet sends 6t m³/s: its mean is 3, but its peak is 6.
    assert!((schedule.river_release[1][0] - 3.).abs() < 1e-10);
    assert!(!schedule.validation.feasible);
    assert!((schedule.validation.operating_limits - 0.5).abs() < 1e-10);
}

#[test]
fn pointwise_arrival_checks_a_trough_between_wave_knots() {
    let mut case = network(1);
    let response = || RiverTransport::Distributed {
        curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
    };
    case.grid = vec![0., 0.5, 1., 1.5, 2.5, 3.];
    case.prices = Series::on_grid(&case.grid, vec![0.; 5]);
    set_limits(&mut case, vec![]);
    case.system.rivers = vec![
        reach("Inlet", "Lake", "Join", response()),
        reach("Tail", "Join", "Sea", response()),
    ];
    for river in &mut case.system.rivers {
        river.history = History::steps(vec![-4., 0.], vec![10.]);
    }
    let least = |flow: f64| {
        Limit::new("Least arrival", Quantity::arrival("Tail"))
            .always()
            .min(flow)
    };
    set_limits(&mut case, vec![least(8.4)]);
    let controls = Controls {
        river_withdrawal: vec![vec![6., 10., 10., 10., 10.], vec![0.; 5]],
        ..Default::default()
    };
    // A deficit of 4 m³/s over [0, 0.5] passes through two unit uniforms.
    // Its largest arriving deficit is 4(F(1.25)-F(0.75)) = 1.75 m³/s.
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.reconstruct(&controls).unwrap();
    assert!(!schedule.validation.feasible);
    assert!((schedule.validation.operating_limits - (8.4 - 8.25) / 100.).abs() < 1e-10);
    set_limits(&mut case, vec![least(8.25)]);
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.feasible);
    let minimum = problem
        .river_release_history(&schedule, "Tail")
        .unwrap()
        .minimum_arrival(1., 1.5)
        .unwrap();
    assert!((minimum.rate - 8.25).abs() < 1e-10);
    assert!((minimum.time - 1.25).abs() < 1e-10);
}

#[test]
fn release_history_retains_arrivals_after_the_planning_horizon() {
    let edges: Vec<_> = (0..=16).map(|i| i as f64 / 8.).collect();
    let transport = RiverTransport::Distributed {
        curves: vec![
            DelayCurve::new(0., edges.clone(), vec![1. / 16.; 16]).unwrap(),
            DelayCurve::new(40., edges, (1..=16).map(|i| i as f64 / 136.).collect()).unwrap(),
        ],
    };
    let cells = 96;
    let grid: Vec<_> = (0..=cells).map(|i| i as f64 / 4.).collect();
    let release = (grid[cells - 1], grid[cells]);
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake("Lake", flat(100.)), lake("Pool", flat(60.))],
            rivers: vec![reach("Tail", "Lake", "Pool", transport.clone())],
            ..Default::default()
        },
        grid,
        vec![0.; cells],
    );
    let mut flow = vec![0.; cells];
    let early = 20;
    flow[early] = 10.;
    flow[cells - 1] = 20.;
    let releases = Series::on_grid(&case.grid, flow);
    set_limits(
        &mut case,
        vec![Limit::new("Prescribed releases", Quantity::flow("Tail")).equal(releases)],
    );
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.solve(&SolveOptions::default()).unwrap().schedule;
    // The first pulse has already arrived in full. Part of the last pulse is
    // still in transit and must not have been added to the downstream pool.
    let late_arrival = transport
        .arrival_volume(release, 20., (0., release.1))
        .unwrap();
    let early_volume = (case.grid[early + 1] - case.grid[early]) * 10. * 3600.;
    let pool_gain = schedule.storage[1].last().unwrap() - schedule.storage[1][0];
    assert!((pool_gain - early_volume - late_arrival).abs() < 0.01);
    let history = problem.river_release_history(&schedule, "Tail").unwrap();
    for offset in [0., 0.6, 1.5, 2.] {
        let time = release.1 + offset;
        let expected = transport
            .arrival_rate(release, 20., time, TimeSide::Right)
            .unwrap();
        let actual = history.arrival_rate(time, TimeSide::Right).unwrap();
        assert!(
            (actual - expected).abs() < 1e-10,
            "at {time}: {actual}, {expected}"
        );
    }
}

#[test]
fn exact_transport_bounded_search_verifies_on_its_own_representation() {
    let (case, _) = unaveraged_step(1400.);
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let report = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-5),
            ..options.clone()
        })
        .unwrap();
    let schedule = report.schedule;
    let exact = 100. * 0.00981 * 0.9 * (6. * 80. + 40.);
    assert!((schedule.objective - exact).abs() < 1e-8);
    assert!(report.bound.expect("a finite bound").upper_bound >= exact - 1e-8);
    let fine = replay_finer(&problem, &schedule);
    assert!((fine.objective - exact).abs() < 1e-8);
}

#[test]
fn restart_preserves_polynomial_releases_and_water_already_in_transit() {
    let (case, suffix) = unaveraged_step(1400.);
    let case = case.with_grid(vec![0., 0.5, 1.]).unwrap();
    let controls = Controls {
        unit_flow: vec![vec![6.; 2], vec![1.; 2]],
        commitment: vec![vec![true; 2]; 2],
        river_withdrawal: vec![vec![0.; 2]; 2],
        ..suffix.clone()
    };
    let problem = Problem::new(&case).unwrap();
    let original = problem.reconstruct(&controls).unwrap();
    assert!(original.validation.feasible);
    let next = problem.restart_case(&original, 0.5).unwrap();
    // The Tail reach emitted 6t before restart, not a held mean.
    let tail = &next.system.rivers[1];
    assert_eq!(tail.history.times, [0., 0.5]);
    assert_eq!(tail.history.values[0], [0., 3.]);
    let saved = serde_json::to_vec(&next).unwrap();
    let restored: ScheduleCase = serde_json::from_slice(&saved).unwrap();
    let replayed = reconstruct(&restored, &suffix);
    assert!(replayed.validation.feasible);
    // Tail arrival is 3t², so the second half contains 3150 m³.
    assert!((replayed.river_arrival_volume[1].iter().sum::<f64>() - 3150.).abs() < 1e-8);
    assert!((replayed.river_storage[1][0] - original.river_storage[1][1]).abs() < 1e-8);
    assert!((replayed.river_storage[1].last().unwrap() - 7200.).abs() < 1e-8);
    assert!((replayed.storage[1].last().unwrap() - 1400.).abs() < 1e-8);
}

fn dispersed_cascade() -> ScheduleCase {
    let mut case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap();
    // Without a spillway, every arrival must pass the lower unit.
    case.system
        .tunnels
        .retain(|t| t.target != "Forebay spillway");
    case.system.rivers.retain(|r| r.name != "Forebay spillway");
    for river in &mut case.system.rivers {
        let RiverTransport::Fixed { delay } = river.transport else {
            unreachable!()
        };
        river.transport = RiverTransport::Distributed {
            curves: vec![DelayCurve::new(0., vec![0., 2. * delay], vec![1.]).unwrap()],
        };
    }
    case
}

#[test]
fn a_unit_without_enough_water_stays_off() {
    let mut case = dispersed_cascade();
    case.grid = (0..=24).map(f64::from).collect();
    case.prices = Series::on_grid(
        &case.grid,
        (0..24)
            .map(|t| {
                let t = f64::from(t);
                60. + 45. * ((t - 8.) * std::f64::consts::PI / 12.).sin()
                    + 12. * (t * std::f64::consts::PI / 6.).sin()
            })
            .collect(),
    );
    set_inflow(&mut case, "Upper A", vec![9.; 24]);
    set_inflow(&mut case, "Upper B", vec![0.; 24]);
    let lake = &mut case.system.reservoirs[1];
    lake.storage.min = lake.initial_storage - 500.;
    let forebay = &mut case.system.reservoirs[2];
    forebay.storage.max = 8000.;
    forebay.initial_storage = 4000.;
    if let StorageCurve::Polynomial { slope, .. } = &mut forebay.level {
        *slope = 0.00125;
    }
    let options = SolveOptions::default();
    let problem = Problem::new(&case).unwrap();
    let report = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.05),
            ..options.clone()
        })
        .unwrap();
    let schedule = report.schedule;
    let bound = report.bound.expect("a finite bound");
    assert_eq!(bound.scope, BoundScope::Case);
    assert!(bound.upper_bound >= schedule.objective);
    let fine = replay_finer(&problem, &schedule);
    // B starts on but has only 500 m³ and no inflow. A single hour at
    // 5 m³/s would require 18,000 m³, so no running hour is feasible.
    assert!(case.system.units[1].history.on.last() == Some(1.));
    assert!(fine.commitment[1].iter().all(|&on| !on));
    assert!(fine.objective > 10_000., "{}", fine.objective);
}

#[test]
fn minimum_arrival_can_require_a_faster_response_than_at_zero_release() {
    let mut c = network(4);
    c.grid = vec![0., 1.];
    c.prices = Series::on_grid(&c.grid, vec![100.]);
    set_limits(&mut c, vec![]);
    c.transport_substeps = 1;
    c.system.rivers = vec![reach(
        "Tailrace",
        "Tailrace junction",
        "Sea",
        RiverTransport::Distributed {
            curves: vec![
                DelayCurve::new(0., vec![2., 3.], vec![1.]).unwrap(),
                DelayCurve::new(40., vec![0., 0.25], vec![1.]).unwrap(),
            ],
        },
    )];
    let mut plant = Plant::new("Station", "Lake", "Sea");
    plant.discharge_river = Some("Tailrace".into());
    c.system.plants.push(plant);
    c.system.units.push(Unit::new(
        "Unit",
        "Station",
        Bounds::new(5., 20.),
        Bounds::new(1., 30.),
        Bounds::new(90., 110.),
        Efficiency::constant(0.9),
    ));
    c.limits
        .push(Limit::new("Least arrival", Quantity::arrival("Tailrace")).min(2.));
    let result = solve(&c);
    assert!(result.controls().unwrap().commitment[0][0]);
    let arrival: f64 = result.river_arrival_volume[0].iter().sum();
    assert!(arrival >= 7200. - 1e-5, "{arrival}");
    let release: f64 = result.unit_flow[0]
        .iter()
        .zip(result.grid.windows(2))
        .map(|(q, interval)| q * (interval[1] - interval[0]) * 3600.)
        .sum();
    assert!((arrival + result.river_storage[0].last().unwrap() - release).abs() < 1e-6);
}

#[test]
fn flow_dependent_split_merge_transport_conserves_every_reservoir_withdrawal() {
    let c = network(4);
    let s = solve(&c);
    for t in 0..s.grid.len() - 1 {
        let seconds = 3600. * (s.grid[t + 1] - s.grid[t]);
        assert!(
            (s.river_release[1][t] - 0.3 * s.river_arrival_volume[0][t] / seconds).abs() < 1e-7
        );
        assert!(
            (s.river_release[2][t] - 0.7 * s.river_arrival_volume[0][t] / seconds).abs() < 1e-7
        );
        assert!(
            (s.river_release[3][t]
                - (s.river_arrival_volume[1][t] + s.river_arrival_volume[2][t]) / seconds)
                .abs()
                < 1e-7
        );
        let water = s.storage[0][t + 1]
            + s.river_storage.iter().map(|r| r[t + 1]).sum::<f64>()
            + s.river_arrival_volume[3][..=t].iter().sum::<f64>();
        assert!((water - 5e5).abs() < 1e-5, "{water}");
    }
}
#[test]
fn transport_cell_refinement_converges_for_changing_flows_at_multiple_river_junctions() {
    let totals: Vec<_> = [2, 4, 8, 16]
        .iter()
        .map(|&cells| {
            let schedule = Problem::new(&network(cells))
                .unwrap()
                .reconstruct(&prescribed_releases())
                .unwrap();
            assert!(schedule.validation.feasible, "{:?}", schedule.validation);
            schedule.river_arrival_volume[3].iter().sum::<f64>()
        })
        .collect();
    assert!(
        (totals[2] - totals[3]).abs() < (totals[0] - totals[3]).abs() * 0.4,
        "{totals:?}"
    );
}

#[test]
fn finer_replay_refines_transport_without_new_gate_decisions() {
    let c = network(1);
    let problem = Problem::new(&c).unwrap();
    let controls = prescribed_releases();
    let mut schedule = problem.reconstruct(&controls).unwrap();
    let mut errors = Vec::new();
    for _ in 0..4 {
        let (fine, error) = problem
            .validate_replay(&schedule, &TimeAccuracy::default())
            .unwrap();
        assert!(fine.validation.feasible, "{:?}", fine.validation);
        assert_eq!(
            fine.controls().unwrap().river_withdrawal,
            controls.river_withdrawal
        );
        let accounted = fine.storage[0].last().unwrap()
            + fine
                .river_storage
                .iter()
                .map(|r| r.last().unwrap())
                .sum::<f64>()
            + fine.river_arrival_volume[3].iter().sum::<f64>();
        assert!((accounted - 5e5).abs() < 1e-5);
        errors.push(error.arrival_volume_difference[3]);
        schedule = fine;
    }
    assert!(errors[0] > 1. && errors[3] < errors[0] * 0.1, "{errors:?}");
}
#[test]
fn a_restart_routes_the_remaining_water_as_the_schedule_did() {
    let case = network(1);
    let problem = Problem::new(&case).unwrap();
    let mut schedule = problem.reconstruct(&prescribed_releases()).unwrap();
    for _ in 0..3 {
        let replay = problem.validate_replay(&schedule, &TimeAccuracy::default());
        schedule = replay.unwrap().0;
    }
    let outlet = |s: &Schedule, from: f64| -> f64 {
        let volumes = s.river_arrival_volume[3].iter();
        let steps = s.time.river_arrival(3).iter().zip(volumes);
        steps.filter(|(t, _)| **t >= from).map(|(_, v)| v).sum()
    };
    let rest = problem.restart_case(&schedule, 0.5).unwrap();
    let mut controls = prescribed_releases();
    for row in &mut controls.river_withdrawal {
        row.remove(0);
    }
    let error = |substeps: usize| {
        let rest = ScheduleCase {
            transport_substeps: substeps,
            ..rest.clone()
        };
        let arrived = outlet(&reconstruct(&rest, &controls), 0.5);
        (arrived - outlet(&schedule, 0.5)).abs()
    };
    // The finer replays divided the river steps of the case further.
    assert!(error(rest.transport_substeps) < 0.1 * error(case.transport_substeps));
}
#[test]
fn invalid_delay_domains_probabilities_and_subdivisions_are_rejected() {
    assert!(DelayCurve::new(0., vec![0., 1.], vec![0.9]).is_err());
    assert!(DelayCurve::new(0., vec![0., 1.], vec![1., 0.1]).is_err());
    let mut c = network(4);
    c.transport_substeps = 0;
    assert!(rejected(&c));
    c.transport_substeps = 1;
    c.system.rivers[0].transport = RiverTransport::Distributed {
        curves: vec![
            DelayCurve::new(1., vec![0., 1.], vec![1.]).unwrap(),
            DelayCurve::new(40., vec![0., 1.], vec![1.]).unwrap(),
        ],
    };
    assert!(rejected(&c));
}

#[test]
fn commitment_optimization_with_outfalls_uses_the_nonlinear_river_responses() {
    let mut c = network(4);
    c.prices = Series::on_grid(&c.grid, vec![60., 90., 40.]);
    // The 5 m³/s of the station are part of the flow into the reach.
    c.limits = vec![
        Limit::new("Inlet flow", Quantity::flow("Inlet"))
            .equal(Series::steps(vec![0., 0.5, 1.5], vec![25., 5., 15.])),
    ];
    let mut plant = Plant::new("Station", "Lake", "Sea");
    plant.discharge_river = Some("Inlet".into());
    c.system.plants.push(plant);
    c.system.units.push(Unit::new(
        "Unit",
        "Station",
        Bounds::new(1., 5.),
        Bounds::new(0.5, 10.),
        Bounds::new(90., 110.),
        Efficiency::constant(0.9),
    ));
    let s = solve(&c);
    assert!(s.commitment[0].iter().all(|&on| on));
    assert!(s.unit_flow[0].iter().all(|q| (*q - 5.).abs() < 1e-5));
    for t in 0..s.grid.len() - 1 {
        let water = s.storage[0][t + 1]
            + s.river_storage.iter().map(|r| r[t + 1]).sum::<f64>()
            + s.river_arrival_volume[3][..=t].iter().sum::<f64>();
        assert!((water - 5e5).abs() < 1e-4);
    }
}

#[test]
fn global_bound_accounts_for_release_dependent_travel_time() {
    let mut case = network(4);
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![0.]);
    set_limits(&mut case, vec![]);
    case.transport_substeps = 1;
    let mut pond = case.system.reservoirs[0].clone();
    pond.name = "Pond".into();
    pond.water_value = 0.01;
    case.system.reservoirs.push(pond);
    case.system.rivers = vec![reach(
        "Reach",
        "Lake",
        "Pond",
        RiverTransport::Distributed {
            curves: vec![
                DelayCurve::new(0., vec![0., 0.25], vec![1.]).unwrap(),
                DelayCurve::new(40., vec![2., 3.], vec![1.]).unwrap(),
            ],
        },
    )];
    let problem = Problem::new(&case).unwrap();
    let schedule = problem
        .reconstruct(&Controls {
            river_withdrawal: vec![vec![10.]],
            ..Default::default()
        })
        .unwrap();
    assert!(schedule.validation.feasible);
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 4.)
        .unwrap();
    // q(1 - q/40) reaches its maximum of 10 m³/s at a release of 20 m³/s.
    // A uniform delay up to a quarter hour delivers seven eighths of that water.
    let maximum = 0.01 * 3600. * (7. / 8.) * 10.;
    assert!((bound.upper_bound - maximum).abs() < 1e-3, "{bound:?}");
}

/// The release is short enough that it reaches the pond and disappears
/// before even the midpoint of an hourly step.
fn narrow_wave() -> (ScheduleCase, Controls) {
    let mut case = network(1);
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![0.]);
    set_limits(&mut case, vec![]);
    let mut pond = case.system.reservoirs[0].clone();
    pond.name = "Pond".into();
    pond.storage = Bounds::new(0., 3200.);
    pond.initial_storage = 1000.;
    case.system.reservoirs.push(pond);
    let mut wave = reach(
        "Wave",
        "Lake",
        "Pond",
        RiverTransport::Distributed {
            curves: vec![DelayCurve::new(0., vec![0.35, 0.36], vec![1.]).unwrap()],
        },
    );
    wave.history = History::steps(vec![-0.2, -0.1, 0.], vec![10., 0.]);
    let outlet = reach("Outlet", "Pond", "Sea", RiverTransport::Fixed { delay: 0. });
    case.system.rivers = vec![wave, outlet];
    let controls = Controls {
        river_withdrawal: vec![vec![0.], vec![1.]],
        ..Default::default()
    };
    (case, controls)
}

#[test]
fn short_distributed_wave_cannot_hide_storage_or_level_violations_between_samples() {
    let (mut case, controls) = narrow_wave();
    let problem = Problem::new(&case).unwrap();
    let coarse = problem.reconstruct(&controls).unwrap();
    let (fine, error) = problem
        .validate_replay(&coarse, &TimeAccuracy::default())
        .unwrap();
    // The peak is attained at 0.259h: 3665.8 m³, while the coarse
    // and twice-refined hydraulic vertices are all below 3200 m³.
    assert!(fine.storage[1].iter().all(|&v| v <= 3200.));
    assert!(!coarse.validation.feasible && !fine.validation.feasible);
    assert!(!error.converged());
    // Only the points between the vertices break the limit, and by its name.
    let broken = problem.violations(&coarse).unwrap();
    assert_eq!(broken[0].name, "Pond.storage", "{broken:?}");

    // A minimum storage limit can also fail between samples. At the leading
    // edge of the wave the withdrawal has already lowered the pond below 600 m³.
    case.system.reservoirs[1].storage = Bounds::new(600., 10000.);
    let problem = Problem::new(&case).unwrap();
    let coarse = problem.reconstruct(&controls).unwrap();
    let (fine, error) = problem
        .validate_replay(&coarse, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.storage[1].iter().all(|&v| v >= 600.));
    assert!(!coarse.validation.feasible && !fine.validation.feasible);
    assert!(!error.converged());
    case.system.reservoirs[1].storage.min = 0.;

    // With ample storage the same wave can still violate a level range.
    let pond = &mut case.system.reservoirs[1];
    pond.storage.max = 10000.;
    pond.level = StorageCurve::Polynomial {
        reference_volume: 1000.,
        elevation: 100.,
        slope: 0.001,
        curvature: 0.,
    };
    let range = |hours: f64, most: f64| {
        Limit::new("Level range", Quantity::level("Pond"))
            .measure(Measure::Range)
            .between(0., hours)
            .max(most)
    };
    set_limits(&mut case, vec![range(1., 2.)]);
    let problem = Problem::new(&case).unwrap();
    let coarse = problem.reconstruct(&controls).unwrap();
    let (fine, _) = problem
        .validate_replay(&coarse, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.storage[1].iter().all(|&v| v <= 3000.));
    assert!(!coarse.validation.feasible && !fine.validation.feasible);

    // The same controls become physically admissible with a wider level range.
    set_limits(&mut case, vec![range(1., 4.)]);
    let problem = Problem::new(&case).unwrap();
    assert!(problem.reconstruct(&controls).unwrap().validation.feasible);

    // Restart preserves the interior crest for a level window that remains open.
    case.grid.push(2.);
    set_limits(&mut case, vec![range(2., 4.)]);
    let mut controls = controls;
    for row in &mut controls.river_withdrawal {
        row.push(0.);
    }
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.feasible);
    let next = problem.restart_case(&schedule, 1.).unwrap();
    let history = &next.system.reservoirs[1].history;
    let maximum = history.values.iter().flatten().copied().fold(0., f64::max);
    assert!((maximum - 3665.8).abs() < 1e-6, "{maximum}");
}

#[test]
fn short_arrival_wave_enforces_the_interior_machine_power_limit() {
    let (mut case, _) = narrow_wave();
    let pond = &mut case.system.reservoirs[1];
    pond.storage = Bounds::new(0., 10_000.);
    pond.initial_storage = 5_000.;
    pond.level = StorageCurve::Polynomial {
        reference_volume: 5_000.,
        elevation: 100.,
        slope: 0.01,
        curvature: 0.,
    };
    for river in ["Wave", "Outlet"] {
        case.limits
            .push(Limit::new(river, Quantity::flow(river)).equal(0.));
    }
    case.system
        .plants
        .push(Plant::new("Station", "Pond", "Sea"));
    case.system.units.push(Unit::new(
        "Turbine",
        "Station",
        Bounds::new(0.5, 2.),
        Bounds::new(0., 1.65),
        Bounds::new(1., 200.),
        Efficiency::constant(0.9),
    ));
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    prescribe(&mut case, "Turbine", vec![true]);
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.solve(&SolveOptions::default()).unwrap().schedule;
    replay_finer(&problem, &schedule);
    let q = schedule.controls().unwrap().unit_flow[0][0];
    // During the falling edge of the arrival wave, the peak is attained
    // when arrival equals discharge, at 0.26 - q/1000 hours.
    let peak_head = 100. + 0.01 * (3600. - 936. * q + 1.8 * q * q);
    let peak_power = 0.00981 * 0.9 * q * peak_head;
    assert!((peak_power - 1.65).abs() < 0.005, "{peak_power}");
    assert!(peak_power <= 1.65 + 1e-5, "{peak_power}");
}

fn limited_pond_wave() -> (ScheduleCase, Controls) {
    let (mut case, controls) = narrow_wave();
    let pond = &mut case.system.reservoirs[1];
    pond.storage.max = 1000.;
    pond.initial_storage = 500.;
    pond.water_value = 1.;
    pond.level = StorageCurve::Polynomial {
        reference_volume: 500.,
        elevation: 100.,
        slope: 0.001,
        curvature: 0.,
    };
    case.system.rivers[0].history.values[0] = vec![1.5];
    let most = |river: &str, flow: f64| Limit::new(river, Quantity::flow(river)).max(flow);
    case.limits.extend([most("Wave", 0.), most("Outlet", 0.2)]);
    (case, controls)
}

#[test]
fn refinement_repairs_a_distributed_peak_hidden_between_endpoints() {
    let (case, mut controls) = limited_pond_wave();
    controls.river_withdrawal[1][0] = 0.02;
    let problem = Problem::new(&case).unwrap();
    let initial = problem.reconstruct(&controls).unwrap();
    assert!(initial.storage[1].iter().all(|v| (0. ..=1000.).contains(v)));
    assert!(!initial.validation.feasible);
    let options = SolveOptions::default();
    let result = problem.refine(&controls, &options).unwrap();
    assert!(result.is_verified(), "{:?}", result.replay);
    replay_finer(&problem, &result);
    assert!(
        (result.objective - 386.0696).abs() < 0.01,
        "{}",
        result.objective
    );
}

#[test]
fn active_storage_limit_on_a_short_wave_can_be_optimized() {
    let (case, _) = limited_pond_wave();
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.solve(&SolveOptions::default()).unwrap().schedule;
    replay_finer(&problem, &schedule);
    // The peak is at t = 0.26 - q/150, where arrival equals
    // withdrawal q. The active storage bound gives 936q - 12q² = 40.
    // The optimal net increase in storage is 540 - 3600q = 386.0696 m³.
    assert!(
        (schedule.objective - 386.0696).abs() < 0.01,
        "{}",
        schedule.objective
    );

    // Persisted plans must reconstruct and pass the same time-accuracy check.
    let restored: Schedule =
        serde_json::from_slice(&serde_json::to_vec(&schedule).unwrap()).unwrap();
    let checked = problem.verify(&restored, &TimeAccuracy::default());
    let restored = checked.unwrap().unwrap();
    assert!((restored.objective - schedule.objective).abs() < 1e-6);
}

#[test]
fn chained_flow_dependent_distributed_merge_and_fork_conserves_water_and_bounds() {
    let mut case = network(4);
    case.grid = vec![0., 1., 2.];
    case.prices = Series::on_grid(&case.grid, vec![10., 40.]);
    set_limits(&mut case, vec![]);
    let mut upper_b = case.system.reservoirs[0].clone();
    upper_b.name = "Lake B".into();
    let mut forebay = case.system.reservoirs[0].clone();
    forebay.name = "Forebay".into();
    forebay.storage = Bounds::new(0., 80_000.);
    forebay.initial_storage = 40_000.;
    forebay.water_value = 0.01;
    forebay.level = StorageCurve::Table(
        TableCurve::new(vec![0., 40_000., 80_000.], vec![100., 102., 104.]).unwrap(),
    );
    case.system.reservoirs.push(upper_b);
    case.system.reservoirs.push(forebay);

    let dist_a = RiverTransport::Distributed {
        curves: vec![
            DelayCurve::new(0., vec![0., 0.5, 1.0], vec![0.4, 0.6]).unwrap(),
            DelayCurve::new(40., vec![0., 0.25, 0.75], vec![0.6, 0.4]).unwrap(),
        ],
    };
    let dist_b = RiverTransport::Distributed {
        curves: vec![
            DelayCurve::new(0., vec![0., 0.5, 1.0], vec![0.3, 0.7]).unwrap(),
            DelayCurve::new(40., vec![0., 0.25, 0.75], vec![0.5, 0.5]).unwrap(),
        ],
    };
    let dist_combined = RiverTransport::Distributed {
        curves: vec![
            DelayCurve::new(0., vec![0., 0.5, 1.0], vec![0.5, 0.5]).unwrap(),
            DelayCurve::new(80., vec![0., 0.25, 0.5], vec![0.7, 0.3]).unwrap(),
        ],
    };

    let river_a = reach("River A", "Lake", "Merge", dist_a);
    let river_b = reach("River B", "Lake B", "Merge", dist_b);
    let mut combined = reach("Combined", "Merge", "Fork", dist_combined);
    combined.capacity = 80.;
    let mut left = reach(
        "Left",
        "Fork",
        "Forebay",
        RiverTransport::Fixed { delay: 0.5 },
    );
    left.allocation = 0.6;
    left.capacity = 48.;
    let mut right = reach(
        "Right",
        "Fork",
        "Forebay",
        RiverTransport::Fixed { delay: 0.75 },
    );
    right.allocation = 0.4;
    right.capacity = 32.;
    let spill = reach(
        "Spill",
        "Forebay",
        "Sea",
        RiverTransport::Fixed { delay: 0. },
    );
    for river in ["River A", "River B", "Spill"] {
        case.limits
            .push(Limit::new(river, Quantity::flow(river)).max(20.));
    }
    case.system.rivers = vec![river_a, river_b, combined, left, right, spill];

    let problem = Problem::new(&case).unwrap();
    let schedule = problem.solve(&SolveOptions::default()).unwrap().schedule;
    assert!(schedule.validation.water_balance < 1e-6);
    replay_finer(&problem, &schedule);

    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 5.)
        .unwrap();
    assert!(
        bound.upper_bound + 1e-3 >= schedule.objective,
        "bound {} < objective {}",
        bound.upper_bound,
        schedule.objective
    );
}

#[test]
fn dispersed_turbine_outfall_respects_a_shared_downstream_capacity() {
    let mut case = network(1);
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    set_limits(&mut case, vec![]);
    let mut plant = Plant::new("Station", "Lake", "Sea");
    plant.discharge_river = Some("Tailrace".into());
    case.system.plants.push(plant);
    for name in ["A", "B", "C"] {
        case.system.units.push(Unit::new(
            name,
            "Station",
            Bounds::new(1., 10.),
            Bounds::new(0., 10.),
            Bounds::new(90., 110.),
            Efficiency::constant(0.9),
        ));
        prescribe(&mut case, name, vec![true]);
    }
    let mut tailrace = reach(
        "Tailrace",
        "Outfall",
        "Join",
        RiverTransport::Distributed {
            curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
        },
    );
    let mut outlet = reach("Outlet", "Join", "Sea", RiverTransport::Fixed { delay: 0. });
    for (capacity, optimum) in [(15., 15.), (40., 30.)] {
        // Arrival ramps from the historical rate to total generation flow.
        // Any increase above a binding limit violates even the first cell mean.
        tailrace.history = History::steps(vec![-1., 0.], vec![optimum]);
        outlet.capacity = capacity;
        case.system.rivers = vec![tailrace.clone(), outlet.clone()];
        for cells in [1, 8, 32] {
            case.transport_substeps = cells;
            let problem = Problem::new(&case).unwrap();
            let options = SolveOptions::default();
            let result = problem
                .solve(&SolveOptions {
                    max_relative_gap: Some(1e-5),
                    ..options.clone()
                })
                .unwrap()
                .reached(1e-5);
            let exact = 100. * 0.00981 * 0.9 * 100. * optimum;
            assert!((result.schedule.objective - exact).abs() < 1e-4);
            assert!(result.bound.upper_bound >= exact - 1e-5);
            let fine = replay_finer(&problem, &result.schedule);
            assert!(
                (fine.river_arrival_volume[1].iter().sum::<f64>() - 3600. * optimum).abs() < 1e-3
            );
        }
    }
}

/// With unit A out of service, its last release arrives at the lower lake in
/// two reaches: 9 m³/s until hour 1 and 6 m³/s until hour 1.75. The second stops
/// within the hour, while the station below runs at one flow. From 1.5 to 1.75 h
/// and from 1.75 to 2 h the net inflows differ by 4 m³/s, or 3600 m³, so the lake
/// must hold at least half of that. Allowing a change at 1.75 h removes the need.
#[test]
fn a_pond_too_small_for_an_arrival_that_stops_makes_the_case_infeasible() {
    let mut case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/cascade.json")).unwrap();
    case.limits
        .push(Limit::new("Outage", Quantity::running("A")).max(0.));
    let solve = |case: &ScheduleCase, room: f64| {
        let mut case = case.clone();
        let pond = &mut case.system.reservoirs[2];
        pond.storage = Bounds::new(0., room);
        pond.initial_storage = room / 2.;
        Problem::new(&case)
            .unwrap()
            .solve(&SolveOptions::default())
            .map(|r| r.schedule)
    };
    assert!(matches!(
        solve(&case, 1780.),
        Err(SolveError::Infeasible { .. })
    ));
    assert!(solve(&case, 1820.).is_ok());
    case.grid = vec![0., 0.5, 1., 1.5, 1.75, 2., 3.];
    assert!(solve(&case, 1000.).is_ok());
}

/// With unit A out of service, a pond of 200 m³ cannot take what still arrives.
/// Dispatch tries to repair the start until its time is up, long after the proof.
#[test]
fn a_start_does_not_hide_that_a_case_is_infeasible() {
    let mut case = dispersed_cascade();
    let start = solve(&case);
    case.limits.push(held("A", false));
    let pond = &mut case.system.reservoirs[2];
    pond.storage = Bounds::new(0., 200.);
    pond.initial_storage = 100.;
    let options = SolveOptions {
        time_limit: 3.,
        ..Default::default()
    };
    let problem = Problem::new(&case).unwrap();
    let error = (problem.search(&options).start(&start).run()).unwrap_err();
    assert!(matches!(error, SolveError::Infeasible { .. }), "{error}");
}

/// An inflow of 10 m³/s stops at 0.5 h. A tunnel to a lake passes it on, but
/// with one flow for the whole hour the pond would have to store 9000 m³.
#[test]
fn a_start_can_lead_to_a_schedule_that_needs_finer_time_steps_than_the_case() {
    let mut case = reservoir_case();
    free_units(&mut case);
    let system = &mut case.system;
    system.reservoirs.extend([
        Reservoir {
            storage: Bounds::new(0., 1000.),
            initial_storage: 500.,
            ..lake("Pond", sloping(100., 2e-3))
        },
        lake("Side lake", flat(101.)),
    ]);
    let link = Tunnel::new("Link", "Pond", "Side lake", 60., Element::loss(0.001));
    system.tunnels = vec![link];
    let delay = RiverTransport::Fixed { delay: 1. };
    let mut inflow = reach("Inflow", "Lake", "Pond", delay);
    inflow.history = History::steps(vec![-1., -0.5, 0.], vec![10., 0.]);
    system.rivers = vec![inflow];
    let start = Controls {
        commitment: vec![vec![false]],
        unit_flow: vec![vec![0.]],
        river_withdrawal: vec![vec![0.]],
        tunnel_opening: vec![vec![1.]],
        ..Default::default()
    };
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let solution = problem.search(&options).start(start).run().unwrap();
    let reason = solution.bound.unwrap_err();
    assert!(reason.contains("on these time steps"), "{reason}");
}

/// Arrivals that change within a step divide it, and the mean level is then a
/// sum with rounding errors, which must not contradict a constant level.
#[test]
fn a_lake_with_constant_level_has_a_bound() {
    for level in [57.9, 100., 812.35] {
        let mut case = reservoir_case();
        free_units(&mut case);
        let system = &mut case.system;
        system.reservoirs[0] = lake("Lake", flat(level));
        system.boundaries[0].head = (level - 60.).into();
        let crest = level + 5.;
        let rating = TableCurve::new(vec![0., crest, crest + 1.], vec![0., 0., 60.]).unwrap();
        let spillway = Tunnel::new("Spillway", "Lake", "Brook", 60., Element::rating(rating));
        system.tunnels = vec![spillway];
        let mut inflow = reach("Inflow", "Spring", "Lake", response());
        inflow.inflow = 1.0.into();
        inflow.history = History::steps(vec![-3., -1.6, -0.45, 0.], vec![10., 3., 7.]);
        let brook = reach(
            "Brook",
            "Outfall",
            "Sea",
            RiverTransport::Fixed { delay: 0. },
        );
        system.rivers = vec![inflow, brook];
        let problem = Problem::new(&case).unwrap();
        problem.solve(&with_gap(0.01)).unwrap().reached(0.01);
    }
}

#[test]
fn a_river_below_dispersed_reaches_is_limited_at_its_peak() {
    // Each delay is uniform over an hour. A held release leaves one reach as a ramp and two
    // as a parabola.
    for reaches in [1, 2] {
        let (mut upper, mut lower) = (lake("Upper", flat(100.)), lake("Lower", flat(0.)));
        upper.water_value = 0.;
        lower.water_value = 0.01;
        let nodes = ["Upper", "Middle", "Below"];
        let mut rivers = vec![river("Last", nodes[reaches], "Lower", 4.)];
        for w in nodes[..=reaches].windows(2) {
            let mut reach = river(&format!("From {}", w[0]), w[0], w[1], 10.);
            reach.transport = RiverTransport::Distributed {
                curves: vec![DelayCurve::new(0., vec![0.5, 1.5], vec![1.]).unwrap()],
            };
            reach.water_value = 0.01;
            rivers.push(reach);
        }
        let case = ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![upper, lower],
                rivers,
                ..Default::default()
            },
            (0..=6).map(f64::from).collect(),
            vec![0.; 6],
        );
        let options = SolveOptions {
            max_relative_gap: Some(0.01),
            ..Default::default()
        };
        let solution = Problem::new(&case).unwrap().solve(&options).unwrap();
        let gap = solution.bound.unwrap().gap.unwrap().relative;
        assert!(gap <= 0.01, "{reaches} reaches: {gap}");
    }
}
