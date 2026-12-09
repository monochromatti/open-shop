use openshop::*;

#[test]
fn objective_bound_distinguishes_free_and_fixed_unit_commitment() {
    let case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                name: "Lake".into(),
                storage: Bounds::new(0., 1e6),
                initial_storage: 5e5,
                water_value: 0.,
                level: StorageCurve::Polynomial {
                    reference_volume: 0.,
                    elevation: 100.,
                    slope: 0.,
                    curvature: 0.,
                },
                operation: Default::default(),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
            plants: vec![Plant::new("Plant", "Lake", "Sea")],
            units: vec![Unit::new(
                "Unit",
                "Plant",
                Bounds::new(0., 10.),
                Bounds::new(0., 20.),
                Bounds::new(100., 100.),
                Efficiency::constant(0.9),
            )],
            ..Default::default()
        },
        vec![0., 1.],
        vec![100.],
    );
    let problem = SchedulingProblem::new(&case).unwrap();
    let mut controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![false]],
        unit_flow: vec![vec![0.]],
        river_opening: vec![],
        tunnel_opening: vec![],
    };
    let schedule = problem.reconstruct(&controls).unwrap();
    let free = problem
        .objective_bound(&schedule, BoundScope::Case, 2.)
        .unwrap();
    assert_eq!(free.feasible_value, 0.);
    let analytic = 100. * 0.00981 * 100. * 0.9 * 10.;
    assert!((free.upper_bound - analytic).abs() < 1e-4);
    let fixed = problem
        .objective_bound(&schedule, BoundScope::ScheduleUnitCommitment, 2.)
        .unwrap();
    assert!(fixed.absolute_gap < 1e-6);
    let improved = problem
        .improve_with_bound(
            &schedule,
            BoundScope::Case,
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
        )
        .unwrap();
    assert!(improved.schedule.validation.feasible);
    assert!((improved.schedule.objective - analytic).abs() < 1e-4);
    assert!(improved.bound.relative_gap < 1e-6);
    controls.commitment[0][0] = true;
    controls.unit_flow[0][0] = 10.;
    let mut schedule = problem.reconstruct(&controls).unwrap();
    schedule.objective = -100.;
    let at_optimum = problem
        .objective_bound(&schedule, BoundScope::Case, 2.)
        .unwrap();
    assert!((at_optimum.feasible_value - analytic).abs() < 1e-8);
    assert!(at_optimum.relative_gap < 1e-6);
}

#[test]
fn global_bound_encloses_the_reconstructed_tabulated_network() {
    let case: ScheduleCase =
        serde_json::from_str(include_str!("../examples/data/tabulated_cascade.json")).unwrap();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem
        .solve(&SolveOptions {
            time_limit: 4.,
            ..Default::default()
        })
        .unwrap();
    assert!(schedule.validation.feasible);
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 3.)
        .unwrap();
    assert_eq!(bound.hydraulic_grid, schedule.grid);
    assert_eq!(bound.transport_substeps, schedule.transport_substeps);
    assert!((bound.feasible_value - schedule.objective).abs() < 1e-5);
    assert!(bound.absolute_gap >= 0. && bound.relative_gap.is_finite());
}

#[test]
fn spatial_bound_couples_penstock_pressure_and_turbine_power() {
    let unit = Unit::new(
        "Unit",
        "Plant",
        Bounds::new(0., 10.),
        Bounds::new(0., 20.),
        Bounds::new(0., 100.),
        Efficiency::constant(0.9),
    );
    let case = ScheduleCase::new(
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
            junctions: vec![Junction {
                name: "Intake".into(),
                head: Bounds::new(0., 100.),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
            tunnels: vec![Tunnel::new("Penstock", "Lake", "Intake", 10., 0.2)],
            plants: vec![Plant::new("Plant", "Intake", "Sea")],
            units: vec![unit],
            ..Default::default()
        },
        vec![0., 1.],
        vec![100.],
    );
    let problem = SchedulingProblem::new(&case).unwrap();
    let controls = Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]],
        unit_flow: vec![vec![5.]],
        river_opening: vec![],
        tunnel_opening: vec![vec![1.]],
    };
    let schedule = problem.reconstruct(&controls).unwrap();
    assert!(schedule.validation.feasible);
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 4.)
        .unwrap();
    // q (100 - 0.2 q²) increases through the unit's rated discharge.
    let exact = 100. * 0.00981 * 0.9 * 10. * (100. - 0.2 * 100.);
    assert!(bound.upper_bound >= exact - 1e-4, "{bound:?}");
    assert!(bound.upper_bound <= exact + 1e-2, "{bound:?}");
    assert!(bound.coupled_upper_bound.is_some());
}

#[test]
fn spatial_bound_preserves_the_measured_mean_and_cubic_efficiency() {
    let efficiency = TurbineTable::new(
        vec![80., 96., 110.],
        vec![
            TableCurve::new(vec![0., 5., 12.], vec![0.79, 0.93, 0.87]).unwrap(),
            TableCurve::new(vec![0., 7., 12.], vec![0.82, 0.95, 0.89]).unwrap(),
            TableCurve::new(vec![0., 6., 12.], vec![0.83, 0.94, 0.88]).unwrap(),
        ],
        vec![Bounds::new(0., 12.); 3],
        TurbineOptions {
            interpolation: DischargeInterpolation::Pchip,
            ..Default::default()
        },
    )
    .unwrap();
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                name: "Lake".into(),
                storage: Bounds::new(0., 100_000.),
                initial_storage: 100_000.,
                water_value: 0.,
                operation: Default::default(),
                level: StorageCurve::Table(
                    TableCurve::new(vec![0., 80_000., 100_000.], vec![80., 92., 110.]).unwrap(),
                ),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
            plants: vec![Plant::new("Plant", "Lake", "Sea")],
            units: vec![Unit::new(
                "Unit",
                "Plant",
                Bounds::new(0., 12.),
                Bounds::new(0., 20.),
                Bounds::new(80., 110.),
                Efficiency::Table(efficiency),
            )],
            ..Default::default()
        },
        vec![0., 1.],
        vec![100.],
    );
    case.operations.push(OperationalSeries {
        object: Object::Unit("Unit".into()),
        attribute: Attribute::Discharge,
        times: vec![0.],
        values: vec![10.],
    });
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem
        .reconstruct(&Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![10.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        })
        .unwrap();
    assert!(schedule.validation.feasible);
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 4.)
        .unwrap();
    assert!(bound.coupled_upper_bound.is_some(), "{bound:?}");
    assert!(bound.absolute_gap < 1e-2, "{bound:?}");
}
