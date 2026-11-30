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
    let problem = SchedulingProblem::new(&case).unwrap();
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
    assert_eq!(bound.routing_grid, schedule.routing_grid);
    assert!((bound.feasible_value - schedule.objective).abs() < 1e-5);
    assert!(bound.absolute_gap >= 0. && bound.relative_gap.is_finite());
}
