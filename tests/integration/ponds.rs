//! Ponds that the flow through them can fill or empty within an hour.
use crate::support::*;
use straum::*;

fn delayed_forebay_case() -> ScheduleCase {
    let mut case = reservoir_case();
    case.system.reservoirs.push(Reservoir {
        storage: Bounds::new(0., 1000.),
        initial_storage: 500.,
        ..lake("Forebay", sloping(45., 0.01))
    });
    case.system.boundaries.push(Boundary {
        name: "Tailwater".into(),
        head: 60.0.into(),
    });
    case.system.plants[0].target = "Tailwater".into();
    case.system.units[0].head = Bounds::new(1., 120.);
    case.system.plants[0].discharge_river = Some("River".into());
    let mut lower = case.system.units[0].clone();
    lower.name = "Lower".into();
    lower.plant = "Downstream".into();
    case.system
        .plants
        .push(Plant::new("Downstream", "Forebay", "Sea"));
    case.system.units.push(lower);
    let mut river = River {
        transport: RiverTransport::Fixed { delay: 0.5 },
        ..river("River", "Outfall", "Forebay", 30.)
    };
    river.history = History::steps(vec![-1., 0.], vec![5.]);
    case.system.rivers.push(river);
    case.grid = vec![0., 0.5, 1.5];
    case.prices = Series::on_grid(&case.grid, vec![-100., 150.]);
    free_units(&mut case);
    prescribe(&mut case, "Unit", vec![true, true]);
    prescribe(&mut case, "Lower", vec![true, true]);
    case
}

#[test]
fn moving_storage_knot_constraints_limit_actual_peak_generation() {
    let mut case = reservoir_case();
    case.grid = vec![0., 0.05];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    let upper = &mut case.system.reservoirs[0];
    upper.storage = Bounds::new(0., 1000.);
    upper.initial_storage = 1000.;
    upper.water_value = 0.;
    upper.level =
        StorageCurve::Table(TableCurve::new(vec![0., 600., 1000.], vec![30., 90., 92.]).unwrap());
    case.system.reservoirs.push(Reservoir {
        storage: Bounds::new(0., 1000.),
        initial_storage: 1000.,
        ..lake("Lower lake", sloping(20., 0.03))
    });
    case.system.plants[0].target = "Lower lake".into();
    case.system
        .plants
        .push(Plant::new("Lower station", "Lower lake", "Sea"));
    let unit = &mut case.system.units[0];
    unit.flow = Bounds::new(2., 5.);
    unit.power = Bounds::new(0., 1.6);
    unit.head = Bounds::new(1., 100.);
    case.system.units.push(Unit::new(
        "Lower unit",
        "Lower station",
        Bounds::new(6., 6.),
        Bounds::new(0., 10.),
        Bounds::new(1., 100.),
        Efficiency::constant(0.9),
    ));
    prescribe(&mut case, "Lower unit", vec![true]);
    let mut controls = Controls {
        commitment: vec![vec![true]; 2],
        unit_flow: vec![vec![4.2], vec![6.]],
        ..Default::default()
    };
    let p = SchedulingProblem::new(&case).unwrap();
    // Both interval endpoints obey the upper machine's power limit, but
    // its working head peaks when the upper storage crosses 600 m³.
    let physical = p.reconstruct(&controls).unwrap();
    for k in [0, physical.grid.len() - 1] {
        let head = case.system.reservoirs[0]
            .level
            .level(physical.storage[0][k])
            .unwrap()
            - case.system.reservoirs[1]
                .level
                .level(physical.storage[1][k])
                .unwrap();
        assert!(
            case.system.units[0]
                .power(controls.unit_flow[0][0], head)
                .unwrap()
                < case.system.units[0].power.max
        );
    }
    assert!(!physical.validation.feasible);
    controls.unit_flow[0][0] = 3.;
    let result = p.refine(&controls, &SolveOptions::default()).unwrap();
    assert!(result.is_verified(), "{:?}", result.replay);
    let q = result.controls().unwrap().unit_flow[0][0];
    // At the moving crossing, t=400/Q seconds and Q*H=28Q+72.
    let optimum = (1.6 / (0.00981 * 0.9) - 72.) / 28.;
    let peak_power = 0.00981 * 0.9 * (28. * q + 72.);
    assert!(peak_power <= 1.6 + 1e-6, "{peak_power}");
    assert!((q - optimum).abs() < 1e-3, "Q={q}, expected {optimum}");
    replay_finer(&p, &result);
}

#[test]
fn measured_forebay_curve_integrates_the_complete_delayed_storage_path() {
    let mut case = delayed_forebay_case();
    case.system.reservoirs[1].level = StorageCurve::Table(
        TableCurve::new(vec![0., 400., 600., 1000.], vec![45., 48., 51., 55.]).unwrap(),
    );
    let result = solve(&case);
    let middle = result.storage[1][1] + 1800. * (result.unit_flow[0][0] - result.unit_flow[1][1]);
    assert!((-0.01..=1000.01).contains(&middle));
    let level = |v: f64| match v {
        v if v < 400. => 45. + 3. * v / 400.,
        v if v < 600. => 48. + 3. * (v - 400.) / 200.,
        v => 51. + 4. * (v - 600.) / 400.,
    };
    let mean = |a: f64, b: f64| {
        if a == b {
            return level(a);
        }
        let (lo, hi) = (a.min(b), a.max(b));
        let mut knots = vec![lo];
        knots.extend([400., 600.].into_iter().filter(|&v| lo < v && v < hi));
        knots.push(hi);
        knots
            .windows(2)
            .map(|w| (w[1] - w[0]) * (level(w[0]) + level(w[1])) / 2.)
            .sum::<f64>()
            / (hi - lo)
    };
    let expected = 0.5 * (mean(result.storage[1][1], middle) + mean(middle, result.storage[1][2]));
    assert!((result.head[1][1] - expected).abs() < 1e-7);
}

/// The income that dispatch reaches does not depend on its start, even if the
/// simulated volume of a small pond is far beyond its limits there.
#[test]
fn dispatch_reaches_the_same_income_from_flows_that_a_pond_cannot_hold() {
    let hours = 24;
    let mut case = delayed_forebay_case();
    case.grid = (0..=hours).map(f64::from).collect();
    case.prices = Series::on_grid(
        &case.grid,
        (0..hours).map(|t| 40. + f64::from(t % 24)).collect(),
    );
    prescribe(&mut case, "Unit", vec![true; hours as usize]);
    prescribe(&mut case, "Lower", vec![true; hours as usize]);
    for reservoir in &mut case.system.reservoirs {
        reservoir.water_value = 0.;
    }
    let problem = SchedulingProblem::new(&case).unwrap();
    let flows = case.system.units[0].flow;
    let income = [
        [flows.max, flows.min],
        [flows.min, flows.max],
        [flows.max; 2],
    ]
    .map(|start| {
        let controls = Controls {
            commitment: vec![vec![true; hours as usize]; 2],
            unit_flow: start.map(|q| vec![q; hours as usize]).to_vec(),
            river_withdrawal: vec![vec![0.; hours as usize]],
            ..Default::default()
        };
        let options = SolveOptions::default();
        let result = problem.refine(&controls, &options).unwrap();
        assert!(result.is_verified(), "{:?}", result.replay);
        result.objective
    });
    for other in &income[1..] {
        assert!((other - income[0]).abs() < 1e-3 * income[0], "{income:?}");
    }
}

#[test]
fn dispersed_forebay_integrates_polynomial_head_without_hydraulic_subdivision() {
    let mut case = delayed_forebay_case();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    prescribe(&mut case, "Unit", vec![true]);
    prescribe(&mut case, "Lower", vec![true]);
    case.system.rivers[0].history.values = vec![vec![6.]];
    case.system.rivers[0].transport = RiverTransport::Distributed {
        curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
    };
    let controls = Controls {
        commitment: vec![vec![true]; 2],
        unit_flow: vec![vec![5.], vec![5.5]],
        river_withdrawal: vec![vec![0.]],
        ..Default::default()
    };
    // Arrival 6-t gives V(t)=500+1800t(1-t), peaking at 950 m³.
    // The two endpoint volumes coincide. The mean of V-500 is 300,
    // while the mean of (V-500)² is 1800²/30.
    for curvature in [0., 1e-6] {
        case.system.reservoirs[1].level = StorageCurve::Polynomial {
            reference_volume: 500.,
            elevation: 50.,
            slope: 0.01,
            curvature,
        };
        let problem = SchedulingProblem::new(&case).unwrap();
        let schedule = problem.reconstruct(&controls).unwrap();
        let expected = 53. + 108000. * curvature;
        assert!(schedule.validation.feasible, "{:?}", schedule.validation);
        assert_eq!(schedule.head[1].len(), 1);
        assert!((schedule.head[1][0] - expected).abs() < 1e-9);
        let fine = replay_finer(&problem, &schedule);
        assert!((fine.objective - schedule.objective).abs() < 1e-6);
    }
}

#[test]
fn delayed_arrival_forces_generation_only_when_the_forebay_is_too_small() {
    let mut case = delayed_forebay_case();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![-100.]);
    free_units(&mut case);
    case.system.units[1].flow.min = 2.5;
    case.system.units[1].power.min = 0.;
    for (lake, elevation) in case.system.reservoirs.iter_mut().zip([100., 50.]) {
        lake.water_value = 0.;
        lake.level = flat(elevation);
    }
    // History supplies 5 m³/s in the first half-hour. With the upper unit
    // off, the second half is dry. An empty forebay needs at least 4500 m³
    // to pass this wave at constant discharge. Equality permits shutdown.
    // Uniform travel times on [0,1] instead give a linear arrival ramp.
    // With shutdown the volume is 9000 t (1-t), peaking at 2250 m³.
    for (transport, threshold) in [
        (RiverTransport::Fixed { delay: 0.5 }, 4500.),
        (
            RiverTransport::Distributed {
                curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
            },
            2250.,
        ),
    ] {
        case.system.rivers[0].transport = transport;
        for (capacity, upstream, downstream) in [(1000., 5., 17000. / 3600.), (threshold, 0., 2.5)]
        {
            let forebay = &mut case.system.reservoirs[1];
            forebay.initial_storage = 0.;
            forebay.storage.max = capacity;
            let mut problem = SchedulingProblem::new(&case).unwrap();
            let options = SolveOptions::default();
            let gap = 1e-5;
            let result = problem
                .solve(&SolveOptions {
                    max_relative_gap: Some(gap),
                    ..options.clone()
                })
                .unwrap()
                .reached(gap);
            let exact: f64 = -100. * 0.00981 * 0.9 * (40. * upstream + 30. * downstream);
            assert_eq!(result.schedule.commitment[0][0], upstream > 0.);
            assert!((result.schedule.objective - exact).abs() < gap * exact.abs());
            assert!(result.bound.upper_bound >= exact - 1e-5);
            replay_finer(&problem, &result.schedule);
        }
    }
}

#[test]
fn endpoint_balance_cannot_hide_overflow_between_control_times() {
    let mut case = delayed_forebay_case();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    case.system.rivers[0].history.values = vec![vec![20.]];
    free_units(&mut case);
    prescribe(&mut case, "Unit", vec![false]);
    prescribe(&mut case, "Lower", vec![true]);
    // Half an hour of 20 m³/s followed by zero cannot be buffered in 1000 m³
    // with a single constant downstream flow, although endpoint balance can.
    assert!(try_solve(&case).is_err());
}

#[test]
fn small_forebay_with_fixed_speed_pump_tracks_moving_head_and_limits() {
    // A 3,000 m³ forebay receives delayed inflow from an upper turbine and
    // feeds a fixed-speed pump back into the upper lake. While the pump runs,
    // its discharge and electrical power must follow its head-dependent
    // characteristic as the forebay level moves, while keeping storage in range.
    let mut upper = lake("Upper", flat(100.));
    upper.storage = Bounds::new(0., 2e6);
    upper.initial_storage = 1e6;
    upper.water_value = 0.02;

    let mut forebay = lake("Forebay", sloping(40., 10. / 3000.));
    forebay.storage = Bounds::new(0., 3000.);
    forebay.initial_storage = 1500.;
    forebay.water_value = 0.;

    let mut generator = Plant::new("Generator", "Upper", "Tailwater");
    generator.discharge_river = Some("River".into());
    let pumping = Plant::new("Pumping", "Forebay", "Upper");

    let mut turbine = Unit::new(
        "Turbine",
        "Generator",
        Bounds::new(1., 2.),
        Bounds::new(0., 5.),
        Bounds::new(10., 100.),
        Efficiency::constant(0.9),
    );
    turbine.switching.startup_cost = 1.0.into();

    let characteristic = PumpCharacteristic::new(
        vec![45., 55., 65.],
        vec![1.3, 1.1, 0.9],
        vec![0.84, 0.86, 0.84],
        Extrapolation::Error,
    )
    .unwrap();
    let mut pump = Unit::new(
        "Pump",
        "Pumping",
        Bounds::new(0.8, 1.4),
        Bounds::new(0., 5.),
        Bounds::new(45., 65.),
        Efficiency::constant(0.85),
    );
    pump.mode = UnitMode::Pump;
    pump.electrical_efficiency = 0.95.into();
    pump.pump_characteristic = Some(characteristic.clone());

    for (transport, use_refine) in [
        (RiverTransport::Fixed { delay: 0.5 }, false),
        (
            RiverTransport::Distributed {
                curves: vec![DelayCurve::new(0., vec![0., 1.], vec![1.]).unwrap()],
            },
            true,
        ),
    ] {
        let mut reach = River {
            transport,
            ..river("River", "Outfall", "Forebay", 10.)
        };
        reach.history = History::steps(vec![-1., 0.], vec![1.0]);

        let grid = vec![0., 1., 2.];
        let case = ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![upper.clone(), forebay.clone()],
                boundaries: vec![Boundary {
                    name: "Tailwater".into(),
                    head: 50.0.into(),
                }],
                plants: vec![generator.clone(), pumping.clone()],
                units: vec![turbine.clone(), pump.clone()],
                rivers: vec![reach],
                ..Default::default()
            },
            grid,
            vec![-80., 120.],
        );

        let mut problem = SchedulingProblem::new(&case).unwrap();
        let schedule = if use_refine {
            // In hour 0 both units run; in hour 1 the distributed tail from
            // hour 0 fills the forebay without overflowing.
            let controls = Controls {
                commitment: vec![vec![true, false], vec![true, false]],
                unit_flow: vec![vec![1.0, 0.0], vec![1.1, 0.0]],
                river_withdrawal: vec![vec![0.0, 0.0]],
                ..Default::default()
            };
            problem.refine(&controls, &SolveOptions::default()).unwrap()
        } else {
            // Over a 10 m forebay head swing the linear pump relaxation has ~4.7% gap.
            let gap = 0.06;
            problem
                .solve(&SolveOptions {
                    max_relative_gap: Some(gap),
                    ..SolveOptions::default()
                })
                .unwrap()
                .reached(gap)
                .schedule
                .into_inner()
        };
        assert!(schedule.is_verified(), "{:?}", schedule.replay);
        // Pumping in hour 0 both earns at the negative price and prevents
        // historical river arrivals from overflowing the 3,000 m³ forebay.
        assert!(schedule.commitment[1][0], "pump should run in hour 0");
        for &v in &schedule.storage[1] {
            assert!((-1e-4..=3000. + 1e-4).contains(&v), "forebay storage {v}");
        }
        let mut active_cells = 0usize;
        for ((&q, &h), &p) in schedule.unit_flow[1]
            .iter()
            .zip(&schedule.unit_head[1])
            .zip(&schedule.unit_power[1])
        {
            if q > 0. {
                active_cells += 1;
                let expected_q = characteristic.discharge(h).unwrap();
                let expected_p = pump.power(q, h).unwrap();
                assert!(
                    (q - expected_q).abs() < 1e-5,
                    "pump flow {q} != characteristic {expected_q} at head {h}"
                );
                assert!(
                    (p - expected_p).abs() < 1e-5,
                    "pump power {p} != {expected_p} at flow {q}, head {h}"
                );
            }
        }
        assert!(active_cells > 0);
        let fine = replay_finer(&problem, &schedule);
        assert!(
            (fine.objective - schedule.objective).abs() <= 1e-3 * schedule.objective.abs().max(1.),
            "coarse={} fine={}",
            schedule.objective,
            fine.objective
        );
    }
}

/// The head drives a pump of fixed speed, and the pump fills the basin, so the
/// levels of the pond must be known before those of the basin.
#[test]
fn a_fixed_speed_pump_through_a_canal_conserves_water() {
    let pond = |name: &str, level, volume| Reservoir {
        storage: Bounds::new(0., 2e4),
        initial_storage: volume,
        ..lake(name, level)
    };
    let mut plant = Plant::new("Pumping", "Pond", "Hall");
    plant.discharge_river = Some("Canal".into());
    let mut pump = Unit::new(
        "Pump",
        "Pumping",
        Bounds::new(0.8, 1.4),
        Bounds::new(0., 5.),
        Bounds::new(45., 65.),
        Efficiency::constant(0.85),
    );
    pump.mode = UnitMode::Pump;
    pump.pump_characteristic = Some(
        PumpCharacteristic::new(
            vec![45., 55., 65.],
            vec![1.3, 1.1, 0.9],
            vec![0.84, 0.86, 0.84],
            Extrapolation::Error,
        )
        .unwrap(),
    );
    let case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![
                pond("Pond", sloping(0., 1e-3), 1.5e4),
                pond("Basin", sloping(50., 1e-4), 1000.),
            ],
            boundaries: vec![Boundary {
                name: "Hall".into(),
                head: 65.0.into(),
            }],
            plants: vec![plant],
            units: vec![pump],
            rivers: vec![river("Canal", "Headworks", "Basin", 10.)],
            ..Default::default()
        },
        vec![0., 1., 2.],
        vec![50.; 2],
    );
    let controls = Controls {
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![1.; 2]],
        river_withdrawal: vec![vec![0.; 2]],
        ..Default::default()
    };
    let problem = SchedulingProblem::new(&case).unwrap();
    let s = problem.reconstruct(&controls).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    let last = s.storage[1].last().unwrap();
    assert!(*last > 5000., "{last}");
    let total = |j: usize| {
        let at = |r: usize| {
            let grid = s.time.node(r);
            let k = grid.iter().position(|&t| t == case.grid[j]).unwrap();
            s.storage[r][k]
        };
        at(0) + at(1)
    };
    for j in 0..3 {
        assert!((total(j) - 1.6e4).abs() < 1e-3, "{}", total(j));
    }
    let s = problem.verify(&s, &TimeAccuracy::default()).unwrap();
    assert!(s.is_verified(), "{:?}", s.replay);
}
