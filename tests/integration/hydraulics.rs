use openshop::*;

fn pressure_loop() -> ScheduleCase {
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
                name: "Lake".into(),
                storage: Bounds::new(0., 1e6),
                initial_storage: 5e5,
                water_value: 0.,
                history: Default::default(),
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 1e-4,
                    curvature: 0.,
                },
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.0.into(),
            }],
            plants: vec![Plant::new("Station", "Intake", "Sea")],
            units: vec![Unit::new(
                "Unit",
                "Station",
                Bounds::new(1., 40.),
                Bounds::new(0., 100.),
                Bounds::new(1., 300.),
                Efficiency::constant(0.9),
            )],
            tunnels: vec![
                Tunnel::new("Left", "Lake", "Intake", 100., Element::loss(0.01)),
                Tunnel::new("Right", "Intake", "Lake", 100., Element::loss(0.04)),
            ],
            ..Default::default()
        },
        vec![0., 1., 1.5],
        vec![100., 20.],
    )
}

#[test]
fn prescribed_controls_reconstruct_pressure_loops_energy_and_reversed_flows() {
    let case = pressure_loop();
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![30.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let schedule = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    for t in 0..2 {
        assert!((schedule.tunnel_flow[0][t] - 20.).abs() < 1e-8);
        assert!((schedule.tunnel_flow[1][t] + 10.).abs() < 1e-8);
        let lake = &case.system.reservoirs[0];
        let mean = lake
            .level
            .mean_level(schedule.storage[0][t], schedule.storage[0][t + 1])
            .unwrap();
        assert!((schedule.head[1][t] - (mean - 4.)).abs() < 1e-8);
        assert!((schedule.unit_power[0][t] - 0.00981 * 30. * (mean - 4.) * 0.9).abs() < 1e-8);
    }
    assert!((schedule.storage[0][2] - 338000.).abs() < 1e-6);
    assert_eq!(controls.unit_flow, vec![vec![30.; 2]]);
}

#[test]
fn prescribed_head_tunnel_checks_peak_discharge_between_mean_steps() {
    let mut case = pressure_loop();
    case.system.plants.clear();
    case.system.units.clear();
    case.system.tunnels = vec![Tunnel::new("Outlet", "Lake", "Sea", 3.1, Element::loss(1.))];
    case.grid = vec![0., 1. / 60.];
    case.prices = Series::on_grid(&case.grid, vec![0.]);
    let reservoir = &mut case.system.reservoirs[0];
    reservoir.storage = Bounds::new(0., 2000.);
    reservoir.initial_storage = 1000.;
    reservoir.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 0.,
        slope: 0.01,
        curvature: 0.,
    };
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![],
        unit_flow: vec![],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.]],
    };
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    // The mean discharge respects the capacity, but the initial head
    // gives sqrt(10) m³/s. The observation must not clip that peak.
    assert!(result.tunnel_flow[0][0] < 3.1);
    assert!(!result.validation.feasible);
    assert!(result.validation.operating_limits > 0.01);
    assert!(result.validation.water_balance < 1e-7);
}

#[test]
fn reconstruction_reports_overdraw_instead_of_clipping_storage() {
    let mut case = pressure_loop();
    case.system.reservoirs[0].storage = Bounds::new(0., 1000.);
    case.system.reservoirs[0].initial_storage = 500.;
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![30.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let schedule = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(!schedule.validation.feasible);
    assert!((schedule.storage[0][2] + 161500.).abs() < 1e-6);
    assert!(schedule.validation.water_balance < 1e-8);
}

#[test]
fn inconsistent_injection_at_a_disconnected_junction_cannot_be_hidden_by_a_pressure_reference() {
    let mut case = pressure_loop();
    for tunnel in &mut case.system.tunnels {
        tunnel.gate = Some(Gate::fixed(0.));
    }
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![1.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![0.; 2]; 2],
    };
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls);
    assert!(
        matches!(result, Err(Error::HydraulicStep { .. })),
        "{result:?}"
    );
}

#[test]
fn optimized_storage_and_transport_agree_with_independent_reconstruction() {
    let case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let solution = problem
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(solution.validation.feasible, "{:?}", solution.validation);
    let reconstructed = problem.reconstruct(&solution.controls().unwrap()).unwrap();
    assert!(
        reconstructed.validation.feasible,
        "{:?}",
        reconstructed.validation
    );
    assert!((reconstructed.objective - solution.objective).abs() < 0.02);
    for (a, b) in reconstructed
        .storage
        .iter()
        .flatten()
        .zip(solution.storage.iter().flatten())
    {
        assert!((a - b).abs() < 0.1, "storage differs by {} m³", a - b);
    }
    for (a, b) in reconstructed
        .river_arrival_volume
        .iter()
        .flatten()
        .zip(solution.river_arrival_volume.iter().flatten())
    {
        assert!((a - b).abs() < 0.1);
    }
}

#[test]
fn invalid_axes_and_off_unit_flows_are_rejected_before_reconstruction() {
    let case = pressure_loop();
    let problem = SchedulingProblem::new(&case).unwrap();
    let mut controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![30.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    controls.commitment[0][0] = false;
    assert!(matches!(
        problem.reconstruct(&controls),
        Err(Error::Input(_))
    ));
    controls.unit_flow[0][0] = 0.;
    controls.tunnel_opening[0].pop();
    assert!(matches!(
        problem.reconstruct(&controls),
        Err(Error::Input(_))
    ));
}

#[test]
fn average_power_below_a_limit_does_not_hide_an_initial_power_peak() {
    let mut case = pressure_loop();
    case.system.units[0].power.max = 13.1;
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![10.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let physical = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(physical.unit_power[0][0] < 13.1);
    assert!(!physical.validation.feasible);
    assert!(physical.validation.operating_limits > 0.001);
}

#[test]
fn optimization_respects_instantaneous_power_as_well_as_interval_average_power() {
    let mut case = pressure_loop();
    case.system.units[0].power.max = 13.1;
    crate::prescribe(&mut case, "Unit", vec![true; 2]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let solution = problem
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(solution.validation.feasible, "{:?}", solution.validation);
    let q = solution.unit_flow[0][0];
    let first_head = 150. - 0.01 * (q * 2. / 3.).powi(2);
    let initial_power = 0.00981 * q * first_head * 0.9;
    assert!((initial_power - 13.1).abs() < 1e-5);
    assert!(solution.unit_power[0][0] < initial_power - 0.1);
    assert!(
        problem
            .reconstruct(&solution.controls().unwrap())
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn electrical_efficiency_does_not_hide_an_instantaneous_power_limit() {
    let mut case = pressure_loop();
    let unit = &mut case.system.units[0];
    unit.power.max = 12.;
    unit.electrical_efficiency = TableCurve::new(vec![0., 12.], vec![0.85, 0.96])
        .unwrap()
        .into();
    crate::prescribe(&mut case, "Unit", vec![true; 2]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let result = problem
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    let q = result.controls().unwrap().unit_flow[0][0];
    let initial_head = 150. - 0.01 * (q * 2. / 3.).powi(2);
    let peak = case.system.units[0].power(q, initial_head).unwrap();
    assert!((peak - 12.).abs() < 1e-5, "{peak}");
    assert!(result.unit_power[0][0] < peak - 0.1);
}

#[test]
fn turbine_table_power_peaks_between_observed_heads_without_extra_time_steps() {
    let mut case = pressure_loop();
    case.system.tunnels.clear();
    case.system.plants[0].source = "Lake".into();
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    let reservoir = &mut case.system.reservoirs[0];
    reservoir.initial_storage = 36000.;
    reservoir.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 130.,
        slope: 100. / 36000.,
        curvature: 0.,
    };
    let unit = &mut case.system.units[0];
    unit.power.max = 11.;
    unit.head = Bounds::new(100., 300.);
    unit.efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![100., 200.],
            vec![
                TableCurve::new(vec![1., 40.], vec![1.; 2]).unwrap(),
                TableCurve::new(vec![1., 40.], vec![0.5; 2]).unwrap(),
            ],
            vec![unit.flow; 2],
            TurbineOptions {
                head_extrapolation: Extrapolation::Linear,
                ..Default::default()
            },
        )
        .unwrap(),
    );
    crate::prescribe(&mut case, "Unit", vec![true]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]],
        unit_flow: vec![vec![10.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let physical = problem.reconstruct(&controls).unwrap();
    // Both endpoint powers and the mean-step power lie below eleven MW.
    for head in [130., 180., 230.] {
        assert!(case.system.units[0].power(10., head).unwrap() < 11.);
    }
    assert!(physical.unit_power[0][0] < 11.);
    assert!(!physical.validation.feasible);
    assert!(physical.validation.operating_limits > 0.003);
    let solution = problem
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(solution.validation.feasible, "{:?}", solution.validation);
    let peak = case.system.units[0]
        .power(solution.unit_flow[0][0], 150.)
        .unwrap();
    assert!((peak - 11.).abs() < 1e-5);
    assert!(solution.unit_power[0][0] < 10.7);
}

#[test]
fn fixed_power_limits_allow_a_constant_head_operating_schedule() {
    let mut case = pressure_loop();
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 150.,
        slope: 0.,
        curvature: 0.,
    };
    case.system.units[0].power = Bounds::new(10., 10.);
    crate::prescribe(&mut case, "Unit", vec![true; 2]);
    let solution = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 5.,
            ..Default::default()
        })
        .unwrap();
    assert!(solution.validation.feasible, "{:?}", solution.validation);
    assert!(
        solution.unit_power[0]
            .iter()
            .all(|p| (p - 10.).abs() < 1e-6)
    );
}

#[test]
fn a_measured_level_knot_cannot_hide_a_head_peak_between_control_edges() {
    let mut case = pressure_loop();
    case.system.tunnels.clear();
    case.system.reservoirs[0].storage = Bounds::new(0., 1e6);
    case.system.reservoirs[0].initial_storage = 72000.;
    case.system.reservoirs[0].level = StorageCurve::Table(
        TableCurve::new(
            vec![0., 36000., 54000., 72000., 1e6],
            vec![200., 200., 250., 250., 250.],
        )
        .unwrap(),
    );
    let mut lower = case.system.reservoirs[0].clone();
    lower.name = "Lower".into();
    lower.level = StorageCurve::Table(
        TableCurve::new(
            vec![0., 36000., 54000., 72000., 1e6],
            vec![100., 100., 100., 150., 150.],
        )
        .unwrap(),
    );
    case.system.reservoirs.push(lower);
    case.system.plants[0] = Plant::new("Station", "Lake", "Lower");
    case.system
        .plants
        .push(Plant::new("Downstream", "Lower", "Sea"));
    case.system.units[0].power.max = 12.;
    case.system.units.push(Unit::new(
        "Downstream unit",
        "Downstream",
        Bounds::new(20., 20.),
        Bounds::new(0., 100.),
        Bounds::new(1., 200.),
        Efficiency::constant(0.9),
    ));
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    crate::prescribe(&mut case, "Unit", vec![true]);
    crate::prescribe(&mut case, "Downstream unit", vec![true]);
    let problem = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]; 2],
        unit_flow: vec![vec![10.], vec![20.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let physical = problem.reconstruct(&controls).unwrap();
    assert!(physical.unit_power[0][0] < 12.);
    assert!(!physical.validation.feasible);
    assert!(physical.validation.operating_limits > 0.1);
    let solution = problem
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 10.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(solution.validation.feasible, "{:?}", solution.validation);
    assert!((solution.unit_flow[0][0] - 12. / (0.00981 * 150. * 0.9)).abs() < 1e-5);
    assert!(
        problem
            .reconstruct(&solution.controls().unwrap())
            .unwrap()
            .validation
            .feasible
    );
}

#[test]
fn floating_pressure_reference_respects_absolute_bounds_without_changing_flow() {
    let mut case = pressure_loop();
    case.system.units.clear();
    case.system.plants.clear();
    // Closed gates leave the level between them free.
    let mut gates = ["Lake", "B"].map(|source| {
        let target = if source == "Lake" { "A" } else { "Sea" };
        Tunnel::new(
            format!("From {source}"),
            source,
            target,
            20.,
            Element::loss(0.1),
        )
    });
    gates
        .iter_mut()
        .for_each(|t| t.gate = Some(Gate::fixed(0.)));
    case.system.tunnels = gates.to_vec();
    let link = Tunnel::new("Link", "A", "B", 20., Element::loss(0.1));
    case.system.tunnels.push(link);
    case.limits.extend([
        Limit::new("A", Quantity::level("A")).min(40.).max(50.),
        Limit::new("B", Quantity::level("B")).min(45.).max(55.),
    ]);
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![],
        unit_flow: vec![],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![0.; 2], vec![0.; 2], vec![1.; 2]],
    };
    let physical = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(physical.validation.feasible, "{:?}", physical.validation);
    for t in 0..2 {
        assert!(physical.head[1][t] >= 45. && physical.head[1][t] <= 50.);
        assert!((physical.head[1][t] - physical.head[2][t]).abs() < 1e-9);
        assert!(physical.tunnel_flow[2][t].abs() < 1e-9);
    }
}

fn outlet_floor_case() -> (ScheduleCase, Controls) {
    let mut case = pressure_loop();
    case.system.tunnels.clear();
    let lake = &mut case.system.reservoirs[0];
    lake.initial_storage = 72000.;
    lake.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 100.,
        slope: 50. / 36000.,
        curvature: 0.,
    };
    let mut lower = lake.clone();
    lower.name = "Lower".into();
    lower.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: -80.,
        slope: 100. / 36000.,
        curvature: 0.,
    };
    case.system.reservoirs.push(lower);
    case.system.plants[0] = Plant::new("Station", "Lake", "Lower");
    case.system.plants[0].outlet = Some(Passage::new(vec![Element::Sill { level: 100. }]));
    case.system
        .plants
        .push(Plant::new("Downstream", "Lower", "Sea"));
    case.system.units[0].power.max = 7.2;
    case.system.units.push(Unit::new(
        "Downstream unit",
        "Downstream",
        Bounds::new(20., 20.),
        Bounds::new(0., 100.),
        Bounds::new(1., 200.),
        Efficiency::constant(0.9),
    ));
    case.grid = vec![0., 1.];
    case.prices = Series::on_grid(&case.grid, vec![100.]);
    crate::prescribe(&mut case, "Unit", vec![true]);
    crate::prescribe(&mut case, "Downstream unit", vec![true]);
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]; 2],
        unit_flow: vec![vec![10.], vec![20.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    (case, controls)
}

#[test]
fn inflow_changes_the_time_of_peak_power() {
    // The downstream reservoir falls through the outlet floor. Until
    // that instant net head rises, then it falls with the upper lake.
    let at_limit = |extra: f64| {
        let (mut case, mut controls) = outlet_floor_case();
        crate::set_inflow(&mut case, "Lower", vec![0.1 + extra / 3600.]);
        // Solve the scalar power limit independently of dispatch.
        let (mut lo, mut hi) = (8., 10.);
        for _ in 0..52 {
            let q = (lo + hi) / 2.;
            let time = 2. / (19.9 - q - extra / 3600.);
            let peak = 0.00981 * q * (100. - 5. * q * time) * 0.9;
            if peak > 7.2 {
                hi = q;
            } else {
                lo = q;
            }
        }
        controls.unit_flow[0][0] = lo;
        let schedule = SchedulingProblem::new(&case)
            .unwrap()
            .reconstruct(&controls)
            .unwrap();
        assert!(schedule.validation.feasible, "{:?}", schedule.validation);
        (case, schedule)
    };
    let (case, s) = at_limit(0.);
    let values = SchedulingProblem::new(&case)
        .unwrap()
        .inflow_values(&s, &SolveOptions::default())
        .unwrap();
    let (loss, gain) = values.directions(1, 0).unwrap();
    for volume in [1., 10., 100.] {
        let left = (s.objective - at_limit(-volume).1.objective) / volume;
        let right = (at_limit(volume).1.objective - s.objective) / volume;
        // The one-sided secants have first-order error. Their average
        // cancels the leading term at this smooth, transverse crossing.
        assert!((loss - left).abs() < 1.2e-7 * volume);
        assert!((gain - right).abs() < 1.2e-7 * volume);
        assert!((gain - (left + right) / 2.).abs() < 5e-8);
    }
}

#[test]
fn roundoff_at_full_storage_does_not_create_a_moving_level_crossing() {
    let (mut case, controls) = outlet_floor_case();
    // The upper lake drains while the lower lake stays full to numerical
    // tolerance. The last table segment lies outside admissible storage.
    let lower = &mut case.system.reservoirs[1];
    lower.storage.max = 72_000.;
    lower.initial_storage = 72_000. - 1e-8;
    lower.level = StorageCurve::Table(
        TableCurve::new(vec![0., 72_000., 80_000.], vec![90., 120., 125.]).unwrap(),
    );
    crate::set_inflow(&mut case, "Lower", vec![10.]);
    let problem = SchedulingProblem::new(&case).unwrap();
    let mut schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    let options = SolveOptions::default();
    let reference = problem.inflow_values(&schedule, &options).unwrap();
    // Simulate an endpoint error of 3e-8 m³ (8.3e-12 m³/s over the hour).
    schedule.storage[1][1] = 72_000. + 2e-8;
    let perturbed = problem.inflow_values(&schedule, &options).unwrap();
    for (a, b) in reference
        .prices()
        .unwrap()
        .iter()
        .zip(perturbed.prices().unwrap())
    {
        assert!((a[0] - b[0]).abs() <= options.tolerance);
    }
}

#[test]
fn crossing_an_outlet_sill_cannot_hide_an_interior_power_peak() {
    let (case, controls) = outlet_floor_case();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let physical = problem.reconstruct(&controls).unwrap();
    for head in [50., 75., 80.] {
        assert!(case.system.units[0].power(10., head).unwrap() < 7.2);
    }
    assert!(physical.unit_power[0][0] < 7.2);
    assert!(!physical.validation.feasible);
    assert!(physical.validation.operating_limits > 0.1);
    let solution = problem
        .solve(&SolveOptions {
            time_limit: 10.,
            ..Default::default()
        })
        .unwrap();
    assert!(solution.validation.feasible, "{:?}", solution.validation);
    let q = solution.unit_flow[0][0];
    let fraction = 2. / (20. - q);
    let peak = 0.00981 * q * (100. - 5. * q * fraction) * 0.9;
    assert!(
        (peak - 7.2).abs() < 1e-5,
        "q {q}, peak {peak}, objective {}, iterations {}, status {:?}",
        solution.objective,
        solution.iterations,
        solution.solver_status
    );
}

#[test]
fn reconstruction_checks_prescribed_commitment_in_addition_to_water_and_pressure() {
    let mut case = pressure_loop();
    crate::prescribe(&mut case, "Unit", vec![true; 2]);
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![false; 2]],
        unit_flow: vec![vec![0.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let physical = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(!physical.validation.feasible);
    assert!(physical.validation.water_balance < 1e-8);
    assert!(physical.validation.pressure_balance < 1e-8);
    assert!(physical.validation.operating_limits > 0.);
}

#[test]
fn a_committed_idle_unit_can_have_negative_head_without_transferring_water_uphill() {
    let mut case = pressure_loop();
    case.system.tunnels.clear();
    case.system.plants[0].source = "Lake".into();
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: -10.,
        slope: 0.,
        curvature: 0.,
    };
    let u = &mut case.system.units[0];
    u.flow = Bounds::new(0., 20.);
    u.power = Bounds::new(0., 20.);
    u.head = Bounds::new(-20., 20.);
    crate::prescribe(&mut case, "Unit", vec![true; 2]);
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let solution = problem
        .solve(&SolveOptions {
            time_limit: 5.,
            tolerance: 1e-11,
            ..Default::default()
        })
        .unwrap();
    assert!(solution.validation.feasible, "{:?}", solution.validation);
    assert!(solution.commitment[0].iter().all(|on| *on));
    assert!(solution.unit_flow[0].iter().all(|q| q.abs() < 1e-8));
    assert!(solution.unit_head[0].iter().all(|h| (h + 10.).abs() < 1e-8));
    assert_eq!(case.system.units[0].power(0., -10.).unwrap(), 0.);
}

#[test]
fn zero_efficiency_cannot_hide_uphill_transfer_through_a_generating_unit() {
    let mut case = pressure_loop();
    case.system.tunnels.clear();
    case.system.plants[0].source = "Lake".into();
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: -10.,
        slope: 0.,
        curvature: 0.,
    };
    let u = &mut case.system.units[0];
    u.flow = Bounds::new(0., 20.);
    u.power = Bounds::new(0., 20.);
    u.head = Bounds::new(-20., 20.);
    u.efficiency = Efficiency::Quadratic {
        peak: 0.9,
        best_flow: 10.,
        flow_curvature: 0.009,
        best_head: 100.,
        head_curvature: 0.,
    };
    crate::prescribe(&mut case, "Unit", vec![true; 2]);
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![20.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let problem = SchedulingProblem::new(&case).unwrap();
    let physical = problem.reconstruct(&controls).unwrap();
    assert!(!physical.validation.feasible);
    assert!(physical.unit_power[0].iter().all(|p| p.abs() < 1e-10));
    assert!(physical.validation.operating_limits >= 0.1);
    assert!(case.system.units[0].power(20., -10.).is_err());
}

#[test]
fn continuous_refinement_improves_revenue_without_changing_discrete_controls() {
    let case = pressure_loop();
    let problem = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![2.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let initial = problem.reconstruct(&controls).unwrap();
    assert!(initial.validation.feasible);
    let result = problem
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 5.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!(result.objective > initial.objective + 100.);
    assert_eq!(result.commitment, controls.commitment);
    assert_eq!(result.tunnel_opening, controls.tunnel_opening);
    let interrupted = problem
        .refine(
            &result.controls().unwrap(),
            &SolveOptions {
                max_iterations: 0,
                time_limit: 5.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(interrupted.validation.feasible);
    assert!(interrupted.objective >= result.objective - 1e-6);
}

#[test]
fn continuous_refinement_cannot_remove_a_commitment_time_restriction() {
    let mut case = pressure_loop();
    case.system.units[0].switching.minimum_up_time = 2.;
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true, false]],
        unit_flow: vec![vec![5., 0.]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(!result.validation.feasible);
    assert_eq!(result.commitment, controls.commitment);
}

#[test]
fn continuous_refinement_restores_infeasible_flows_before_improving_revenue() {
    let mut case = pressure_loop();
    case.system.units[0].power = Bounds::new(10., 20.);
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![40.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let problem = SchedulingProblem::new(&case).unwrap();
    assert!(!problem.reconstruct(&controls).unwrap().validation.feasible);
    let result = problem
        .refine(
            &controls,
            &SolveOptions {
                time_limit: 5.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(result.validation.feasible, "{:?}", result.validation);
    assert!(
        result.unit_power[0]
            .iter()
            .all(|p| *p >= 10. - 1e-5 && *p <= 20. + 1e-5)
    );
    assert!(result.unit_flow[0].iter().all(|q| *q < 40.));
    assert_eq!(result.commitment, controls.commitment);
    assert_eq!(result.tunnel_opening, controls.tunnel_opening);
}

fn serial_turbines() -> ScheduleCase {
    let mut c = pressure_loop();
    c.grid = vec![0., 1.];
    c.prices = Series::on_grid(&c.grid, vec![100.]);
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 100.,
        slope: 0.,
        curvature: 0.,
    };
    c.system.boundaries[0].head = 20.0.into();
    c.system.tunnels.clear();
    c.system.plants = vec![
        Plant::new("Upper", "Lake", "Intermediate"),
        Plant::new("Lower", "Intermediate", "Sea"),
    ];
    c.system.units = [0.9, 0.8]
        .into_iter()
        .zip(["Upper", "Lower"])
        .map(|(eta, name)| {
            Unit::new(
                name,
                name,
                Bounds::new(20., 20.),
                Bounds::new(0., 100.),
                Bounds::new(1., 79.),
                Efficiency::constant(eta),
            )
        })
        .collect();
    crate::free_units(&mut c);
    crate::prescribe(&mut c, "Upper", vec![true]);
    crate::prescribe(&mut c, "Lower", vec![true]);
    c
}

#[test]
fn optimized_serial_turbines_retain_their_pressure_allocation_during_reconstruction() {
    let c = serial_turbines();
    let mut p = SchedulingProblem::new(&c).unwrap();
    let s = p
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        })
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    // A metre of head produces more power in the upper, more efficient machine.
    let expected = 100. * 0.00981 * 20. * (79. * 0.9 + 0.8);
    assert!(
        (s.objective - expected).abs() < 1e-5,
        "revenue {} instead of {expected}",
        s.objective
    );
    let replay = p.reconstruct(&s.controls().unwrap()).unwrap();
    assert!(replay.validation.feasible);
    assert!((replay.objective - s.objective).abs() < 1e-7);
}

#[test]
fn specified_intermediate_pressure_is_retained_when_series_discharge_does_not_determine_it() {
    for pressure in [21., 99.] {
        let mut c = serial_turbines();
        c.limits
            .push(Limit::new("Pressure", Quantity::level("Intermediate")).equal(pressure));
        let input = Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]; 2],
            unit_flow: vec![vec![20.]; 2],
            river_withdrawal: vec![],
            tunnel_opening: vec![],
        };
        let s = SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&input)
            .unwrap();
        assert!(s.validation.feasible, "{:?}", s.validation);
        assert!((s.head[1][0] - pressure).abs() < 1e-9);
        let expected = 100. * 0.00981 * 20. * ((100. - pressure) * 0.9 + (pressure - 20.) * 0.8);
        assert!((s.objective - expected).abs() < 1e-8);
    }
}

#[test]
fn pressure_guesses_select_a_free_allocation_without_overriding_fixed_heads() {
    let c = serial_turbines();
    let input = Controls {
        reserve_capacity: None,
        head_guess: Some(HeadGuess {
            grid: c.grid.clone(),
            head: vec![vec![999.], vec![40.], vec![-999.]],
        }),
        commitment: vec![vec![true]; 2],
        unit_flow: vec![vec![20.]; 2],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&input)
        .unwrap();
    assert!(s.validation.feasible);
    assert!((s.head[0][0] - 100.).abs() < 1e-9 && (s.head[2][0] - 20.).abs() < 1e-9);
    assert!((s.objective - 100. * 0.00981 * 20. * (60. * 0.9 + 20. * 0.8)).abs() < 1e-8);
}

#[test]
fn an_incorrect_pressure_guess_cannot_replace_an_anchored_tunnel_pressure_equation() {
    let c = pressure_loop();
    let input = Controls {
        reserve_capacity: None,
        head_guess: Some(HeadGuess {
            grid: c.grid.clone(),
            head: vec![vec![1000.; 2]; 3],
        }),
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![30.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&input)
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    let r = &c.system.reservoirs[0];
    for t in 0..2 {
        let mean = r
            .level
            .mean_level(s.storage[0][t], s.storage[0][t + 1])
            .unwrap();
        assert!((s.head[1][t] - (mean - 4.)).abs() < 1e-8);
    }
    let mut incompatible = c.clone();
    let low = Limit::new("Low", Quantity::level("Intake")).max(10.);
    incompatible.limits.push(low);
    let outside = SchedulingProblem::new(&incompatible)
        .unwrap()
        .reconstruct(&input)
        .unwrap();
    assert!(!outside.validation.feasible);
    assert!(
        outside.head[1][0] > 10.,
        "the solved state must not be clipped to the initial guess bounds"
    );
    let mut invalid = input;
    invalid.head_guess.as_mut().unwrap().head[0][0] = f64::NAN;
    assert!(matches!(
        SchedulingProblem::new(&c).unwrap().reconstruct(&invalid),
        Err(Error::Input(_))
    ));
}

#[test]
fn finer_state_arrays_recover_held_controls_and_original_energy_windows() {
    let c = pressure_loop();
    let coarse_controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![30.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]; 2],
    };
    let coarse = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&coarse_controls)
        .unwrap();
    let mut fine_case = c.clone();
    fine_case.grid = vec![0., 0.25, 1., 1.25, 1.5];
    fine_case.prices = Series::on_grid(&fine_case.grid, vec![100., 100., 20., 20.]);
    let fine_controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 4]],
        unit_flow: vec![vec![30.; 4]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 4]; 2],
    };
    let mut fine = SchedulingProblem::new(&fine_case)
        .unwrap()
        .reconstruct(&fine_controls)
        .unwrap();
    assert!(coarse.validation.feasible && fine.validation.feasible);
    fine.operating_grid = c.grid.clone();
    let controls = fine.controls().unwrap();
    let replay = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(replay.validation.feasible);
    assert!((replay.objective - coarse.objective).abs() < 1e-7);
    let mean_power = fine.net_power(&c).unwrap();
    for (mean, expected) in mean_power.iter().zip(&coarse.unit_power[0]) {
        assert!((mean - expected).abs() < 1e-9);
    }
    let energy_revenue: f64 = mean_power
        .iter()
        .zip(c.grid.windows(2))
        .map(|(p, w)| p * c.prices.at(w[0]).unwrap() * (w[1] - w[0]))
        .sum();
    assert!((energy_revenue - fine.objective).abs() < 1e-7);
    let problem = SchedulingProblem::new(&c).unwrap();
    let mut variable_release = fine.clone();
    variable_release.unit_flow[0][0] += 3.;
    variable_release.unit_flow[0][1] -= 1.;
    assert!(matches!(
        problem.validate_replay(&variable_release, &TimeAccuracy::default()),
        Err(Error::Input(_))
    ));
    assert!(matches!(
        problem.restart_case(&variable_release, 1.),
        Err(Error::Input(_))
    ));
    fine.commitment[0][1] = false;
    assert!(matches!(fine.controls(), Err(Error::Input(_))));
}

#[test]
fn head_starting_profiles_use_time_window_means_on_different_partitions() {
    let mut c = serial_turbines();
    c.grid = vec![0., 0.5, 1.];
    c.prices = Series::on_grid(&c.grid, vec![100.; 2]);
    crate::free_units(&mut c);
    crate::prescribe(&mut c, "Upper", vec![true; 2]);
    crate::prescribe(&mut c, "Lower", vec![true; 2]);
    let mut input = Controls {
        reserve_capacity: None,
        head_guess: Some(HeadGuess {
            grid: vec![0., 0.25, 1.],
            head: vec![vec![100.; 2], vec![21., 73.], vec![20.; 2]],
        }),
        commitment: vec![vec![true; 2]; 2],
        unit_flow: vec![vec![20.; 2]; 2],
        river_withdrawal: vec![],
        tunnel_opening: vec![],
    };
    let p = SchedulingProblem::new(&c).unwrap();
    let s = p.reconstruct(&input).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.head[1][0] - 47.).abs() < 1e-9 && (s.head[1][1] - 73.).abs() < 1e-9);
    assert!((s.objective - 1334.16).abs() < 1e-8);
    input.head_guess.as_mut().unwrap().grid[1] = 1.;
    assert!(matches!(p.reconstruct(&input), Err(Error::Input(_))));
}

/// Lake to intake through an ideal (zero-resistance) metered link, then a
/// unit to the sea. The link caps the unit at 15 m³/s.
fn ideal_intake() -> ScheduleCase {
    let mut c = pressure_loop();
    let mut link = Tunnel::new("Link", "Lake", "Intake", 15., Passage::default());
    link.gate = Some(Gate::positions([0., 1.]));
    c.system.tunnels = vec![link];
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 100.,
        slope: 0.,
        curvature: 0.,
    };
    crate::set_limits(&mut c, vec![Limit::new("Meter", Quantity::flow("Link"))]);
    c
}

#[test]
fn an_ideal_link_keeps_distinct_nodes_equal_heads_and_its_flow_cap() {
    let c = ideal_intake();
    let mut problem = SchedulingProblem::new(&c).unwrap();
    let s = problem.solve(&SolveOptions::default()).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    for t in 0..2 {
        // Equal heads at the open ideal link; its capacity binds the unit.
        assert!((s.head[1][t] - 100.).abs() < 1e-7, "{:?}", s.head);
        assert!((s.tunnel_flow[0][t] - 15.).abs() < 1e-6);
        assert!((s.unit_flow[0][t] - 15.).abs() < 1e-6);
        assert!((s.limits[0].values[t] - 15.).abs() < 1e-6);
        assert!((s.unit_power[0][t] - 0.00981 * 15. * 100. * 0.9).abs() < 1e-6);
    }
    let (fine, error) = problem
        .validate_replay(&s, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
    let bounded = SchedulingProblem::new(&c)
        .unwrap()
        .solve_with_gap(&SolveOptions::default(), 1e-4)
        .unwrap();
    assert!(bounded.bound.upper_bound >= s.objective - 1e-6);
    assert!(bounded.bound.upper_bound - s.objective < 1e-3 * s.objective.abs());
}

#[test]
fn a_shut_ideal_link_carries_no_flow_and_does_not_tie_heads() {
    let mut c = ideal_intake();
    crate::prescribe(&mut c, "Unit", vec![false; 2]);
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![false; 2]],
        unit_flow: vec![vec![0.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![0.; 2]],
    };
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.tunnel_flow[0].iter().all(|q| *q == 0.));
    assert!(s.storage[0].iter().all(|v| (*v - 5e5).abs() < 1e-9));
    // The isolated intake takes a head within its bounds, not the lake level.
    assert!(
        s.head[1]
            .iter()
            .zip(&s.head[0])
            .all(|(j, l)| (j - l).abs() > 1.)
    );
}

#[test]
fn ideal_links_with_an_undetermined_flow_split_are_rejected() {
    // An ideal outfall leaves the target balance, so its flow is free.
    let mut c = ideal_intake();
    c.system.tunnels[0].discharge_river = Some("Spill".into());
    c.system.rivers.push(River {
        minimum_flow: 0.,
        switching: Default::default(),
        name: "Spill".into(),
        source: "Outfall".into(),
        target: "Sea".into(),
        capacity: 20.,
        transport: RiverTransport::Fixed { delay: 0. },
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: Default::default(),
    });
    let error = SchedulingProblem::new(&c).err().unwrap().to_string();
    assert!(error.contains("zero-resistance"), "{error}");
    // Parallel ideal links between the same nodes form a loop.
    let mut c = ideal_intake();
    c.system.tunnels.push(Tunnel::new(
        "Twin",
        "Lake",
        "Intake",
        15.,
        Passage::default(),
    ));
    assert!(SchedulingProblem::new(&c).is_err());
    // A path of ideal links between two fixed heads.
    let mut c = ideal_intake();
    c.system.tunnels.push(Tunnel::new(
        "Spill",
        "Intake",
        "Sea",
        15.,
        Passage::default(),
    ));
    assert!(SchedulingProblem::new(&c).is_err());
    // A positive gate resistance keeps the link non-ideal; a loop is then fine.
    let mut c = ideal_intake();
    let gate = Element::gate_with_loss(vec![0.1, 1.], vec![0.1, 0.01]).unwrap();
    let twin = Tunnel::new("Twin", "Lake", "Intake", 15., Passage::new(vec![gate]));
    c.system.tunnels.push(twin);
    assert!(SchedulingProblem::new(&c).is_ok());
}

#[test]
fn a_name_where_only_one_tunnel_ends_is_no_junction() {
    let mut c = pressure_loop();
    assert_eq!(c.system.junctions(), ["Intake"]);
    c.system.tunnels[1].source = "Intke".into();
    assert!(matches!(
        SchedulingProblem::new(&c),
        Err(Error::Input(message)) if message.starts_with("Intke")
    ));
}

#[test]
fn turbines_in_series_keep_the_head_between_the_levels_around_them() {
    for (pressure, possible) in [(19., false), (21., true), (99., true), (101., false)] {
        let mut c = serial_turbines();
        c.limits
            .push(Limit::new("Pressure", Quantity::level("Intermediate")).equal(pressure));
        assert_eq!(SchedulingProblem::new(&c).is_ok(), possible, "{pressure}");
    }
}

#[test]
fn a_pump_raises_the_head_at_a_junction_above_every_lake() {
    let mut c = pressure_loop();
    c.system.plants = vec![Plant::new("Station", "Sea", "Intake")];
    c.system.units[0].mode = UnitMode::Pump;
    c.system.tunnels = vec![Tunnel::new(
        "Rising",
        "Intake",
        "Lake",
        40.,
        Element::loss(0.1),
    )];
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true; 2]],
        unit_flow: vec![vec![30.; 2]],
        river_withdrawal: vec![],
        tunnel_opening: vec![vec![1.; 2]],
    };
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!((s.head[1][0] - s.head[0][0] - 0.1 * 30. * 30.).abs() < 1e-8);
    assert_eq!(s.validation.operating_limits, 0., "{:?}", s.validation);
}

#[test]
fn a_level_limit_at_a_junction_restricts_the_flow_to_it() {
    // The tunnels share the draw q, which lowers the intake by q² / 225.
    let mut c = pressure_loop();
    crate::free_units(&mut c);
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 100.,
        slope: 0.,
        curvature: 0.,
    };
    let limit = Limit::new("Submerged", Quantity::level("Intake"));
    c.limits
        .push(limit.min(Series::steps(vec![0., 1.], vec![99., 0.])));
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .solve(&SolveOptions::default())
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_flow[0][0] - 15.).abs() < 1e-3, "{:?}", s.unit_flow);
    assert!((s.unit_flow[0][1] - 40.).abs() < 1e-3);
}
