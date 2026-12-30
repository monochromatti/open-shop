use crate::support::*;
use straum::*;

#[test]
fn objective_bound_distinguishes_free_and_fixed_unit_commitment() {
    let case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake("Lake", flat(100.))],
            boundaries: vec![sea(0.)],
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
    let problem = Problem::new(&case).unwrap();
    let mut controls = Controls {
        commitment: vec![vec![false]],
        unit_flow: vec![vec![0.]],
        ..Default::default()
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
    let options = with_gap(0.);
    let improved = problem.search(&options).start(&schedule).run().unwrap();
    let improved_schedule = improved.schedule;
    assert!((improved_schedule.objective - analytic).abs() < 1e-4);
    assert!(improved.bound.expect("a finite bound").relative_gap < 1e-6);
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
        serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap();
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.solve(&SolveOptions::default()).unwrap().schedule;
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 1.)
        .unwrap();
    assert!((bound.feasible_value - schedule.objective).abs() < 1e-5);
    assert!(bound.upper_bound >= schedule.objective);
    assert!(bound.relative_gap < 0.1, "{bound:?}");
}

fn penstock_case() -> ScheduleCase {
    let unit = Unit::new(
        "Unit",
        "Plant",
        Bounds::new(0., 10.),
        Bounds::new(0., 20.),
        Bounds::new(0., 100.),
        Efficiency::constant(0.9),
    );
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake("Lake", flat(100.))],
            boundaries: vec![sea(0.)],
            tunnels: vec![Tunnel::new(
                "Penstock",
                "Lake",
                "Intake",
                10.,
                Element::loss(0.2),
            )],
            plants: vec![Plant::new("Plant", "Intake", "Sea")],
            units: vec![unit],
            ..Default::default()
        },
        vec![0., 1.],
        vec![100.],
    )
}

#[test]
fn spatial_bound_couples_penstock_pressure_and_turbine_power() {
    let case = penstock_case();
    let problem = Problem::new(&case).unwrap();
    let controls = Controls {
        commitment: vec![vec![true]],
        unit_flow: vec![vec![5.]],
        tunnel_opening: vec![vec![1.]],
        ..Default::default()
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

    // Without a schedule, the search must close the gap by itself.
    let cold = Problem::new(&case)
        .unwrap()
        .solve(&with_gap(1e-5))
        .unwrap()
        .reached(1e-5);
    assert!((cold.schedule.objective - exact).abs() <= 1e-5 * exact);
    assert!(cold.bound.relative_gap <= 1e-5, "{:?}", cold.bound);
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
                storage: Bounds::new(0., 100_000.),
                initial_storage: 100_000.,
                ..lake(
                    "Lake",
                    StorageCurve::Table(
                        TableCurve::new(vec![0., 80_000., 100_000.], vec![80., 92., 110.]).unwrap(),
                    ),
                )
            }],
            boundaries: vec![sea(0.)],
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
    case.limits
        .push(Limit::new("Plan", Quantity::flow("Unit")).equal(10.));
    let problem = Problem::new(&case).unwrap();
    let schedule = problem
        .reconstruct(&Controls {
            commitment: vec![vec![true]],
            unit_flow: vec![vec![10.]],
            ..Default::default()
        })
        .unwrap();
    assert!(schedule.validation.feasible);
    let bound = problem
        .objective_bound(&schedule, BoundScope::Case, 4.)
        .unwrap();
    assert!(bound.absolute_gap < 1e-2, "{bound:?}");
}

fn parallel_case() -> ScheduleCase {
    let curve = TableCurve::new(vec![0., 8.], vec![0.9, 0.9]).unwrap();
    let table = TurbineTable::new(
        vec![50., 100.],
        vec![curve; 2],
        vec![Bounds::new(0., 8.); 2],
        Default::default(),
    )
    .unwrap();
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake("Lake", flat(100.))],
            boundaries: vec![sea(0.)],
            tunnels: vec![
                Tunnel::new("Supply", "Lake", "Fork", 12., Element::loss(0.05)),
                Tunnel::new("Left", "Fork", "A", 8., Element::loss(0.2)),
                Tunnel::new("Right", "Fork", "B", 8., Element::loss(0.05)),
            ],
            plants: vec![
                Plant::new("First", "A", "Sea"),
                Plant::new("Second", "B", "Sea"),
            ],
            units: [("One", "First"), ("Two", "Second")]
                .map(|(name, plant)| {
                    Unit::new(
                        name,
                        plant,
                        Bounds::new(0., 8.),
                        Bounds::new(0., 20.),
                        Bounds::new(50., 100.),
                        Efficiency::Table(table.clone()),
                    )
                })
                .to_vec(),
            ..Default::default()
        },
        vec![0., 1.],
        vec![100.],
    )
}

#[test]
fn single_penstock_bound_covers_drawdown_after_cold_projection() {
    let mut case = penstock_case();
    let lake = &mut case.system.reservoirs[0];
    lake.storage.max = lake.initial_storage;
    lake.level = StorageCurve::Polynomial {
        reference_volume: lake.initial_storage,
        elevation: 100.,
        slope: 1e-4,
        curvature: 0.,
    };
    case.system.units[0].head.min = 40.;
    let curve = TableCurve::new(vec![0., 10.], vec![0.9, 0.9]).unwrap();
    case.system.units[0].efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![40., 100.],
            vec![curve; 2],
            vec![Bounds::new(0., 10.); 2],
            Default::default(),
        )
        .unwrap(),
    );
    // Net head is 100 - 0.18 q - 0.2 q². The derivative of q times
    // this head is positive throughout [0,10], even at full discharge.
    let exact = 100. * 0.00981 * 0.9 * 10. * (100. - 1.8 - 20.);
    let accuracy = 1e-3;
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    for _ in 0..2 {
        let result = problem
            .solve(&SolveOptions {
                max_relative_gap: Some(accuracy / exact),
                ..options.clone()
            })
            .unwrap()
            .reached(accuracy / exact);
        assert!(result.bound.upper_bound >= exact - 1e-4);
        assert!((result.schedule.objective - exact).abs() < accuracy);
        replay_finer(&problem, &result.schedule);
    }
}

#[test]
fn parallel_penstocks_bound_a_falling_forebay_on_both_passes() {
    let mut case = parallel_case();
    case.system.reservoirs[0].storage.max = 5e5;
    case.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 5e5,
        elevation: 100.,
        slope: 1e-4,
        curvature: 0.,
    };
    // The mean forebay drops by 0.18 F metres. Even including this
    // term the optimum is at the supply limit with a 1:2 flow split.
    let exact = 100. * 0.00981 * 0.9 * 12. * (100. - 0.18 * 12. - 7.2 - 3.2);
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let cold = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.05),
            ..options.clone()
        })
        .unwrap()
        .reached(0.05);
    let warm = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.05),
            ..options.clone()
        })
        .unwrap()
        .reached(0.05);
    for result in [&cold, &warm] {
        assert!(result.bound.upper_bound >= exact - 1e-4);
        assert!(result.schedule.objective <= exact + 1e-4);
        assert!(result.bound.upper_bound < exact * (1. + 1e-3));
    }
}

#[test]
fn idle_parallel_penstock_and_outlet_floor_close_the_linear_bound() {
    let mut case = parallel_case();
    case.system.tunnels[0].passage = Passage::default();
    case.system.tunnels[2].capacity = 12.;
    case.system.plants[1].outlet = Some(Passage::new(vec![Element::Sill { level: 5. }]));
    prescribe(&mut case, "One", vec![false]);
    // The lossless supply can deliver 12. At that reference flow the
    // minimum-loss split is (4, 8). The left plant is off, so only the
    // tangent for the right branch contributes, exactly at its optimum.
    let exact = 100. * 0.00981 * 0.9 * 8. * (100. - 5. - 0.05 * 8. * 8.);
    let problem = Problem::new(&case).unwrap();
    let gap = 1e-6;
    let result = problem.solve(&with_gap(gap)).unwrap().reached(gap);
    assert!((result.schedule.objective - exact).abs() < 1e-4);
    assert!((result.bound.upper_bound - exact).abs() < gap * exact);
}

#[test]
fn parallel_penstocks_enclose_the_analytic_optimum() {
    let case = parallel_case();
    let problem = Problem::new(&case).unwrap();
    // At fixed total discharge, branch dissipation is minimal at q_B = 2 q_A.
    // Total power then increases up to the supply capacity of 12 m³/s.
    let schedule = problem
        .reconstruct(&Controls {
            commitment: vec![vec![true]; 2],
            unit_flow: vec![vec![4.], vec![8.]],
            tunnel_opening: vec![vec![1.]; 3],
            ..Default::default()
        })
        .unwrap();
    let exact = 100. * 0.00981 * 0.9 * 12. * (100. - 7.2 - 3.2);
    assert!((schedule.objective - exact).abs() < 1e-4);
    let options = with_gap(1e-5);
    let search = problem.search(&options).start(&schedule);
    let result = search.run().unwrap().reached(1e-5);
    assert!(result.bound.upper_bound >= exact - 1e-5);
}

#[test]
fn cold_dispatch_restores_the_minimum_head_at_a_binding_discharge() {
    let mut case = penstock_case();
    case.system.units[0].head.min = 90.;
    // The compact water balance permits 10 m³/s. The head law requires
    // 100 - 0.2 q² >= 90. Power increases throughout the feasible range.
    let optimum = 50_f64.sqrt();
    let exact = 100. * 0.00981 * 0.9 * optimum * 90.;
    // Projection alone may stop short of a revenue optimum. A tighter
    // request must continue until the physical gap closes.
    let projected = Problem::new(&case)
        .unwrap()
        .solve(&with_gap(0.6))
        .unwrap()
        .reached(0.6);
    assert!(projected.schedule.objective <= exact + 1e-4);
    let result = Problem::new(&case)
        .unwrap()
        .solve(&with_gap(1e-5))
        .unwrap()
        .reached(1e-5);
    assert!(
        (result.schedule.objective - exact).abs() < 1e-3,
        "{} {exact} {:?}",
        result.schedule.objective,
        result.bound
    );
    assert!(result.bound.upper_bound >= exact - 1e-5);
}

#[test]
fn reservoir_planes_bound_drawdown_through_oppositely_oriented_pipes() {
    let mut case = penstock_case();
    let lake = &mut case.system.reservoirs[0];
    lake.storage.max = lake.initial_storage;
    lake.level = StorageCurve::Polynomial {
        reference_volume: lake.initial_storage,
        elevation: 100.,
        slope: 5e-4,
        curvature: 0.,
    };
    // The pipes carry 2/3 and 1/3 of the draw. Their common loss is
    // q² / 150, independent of the orientation of the second pipe.
    case.system.tunnels = vec![
        Tunnel::new("Supply", "Lake", "Intake", 10., Element::loss(0.015)),
        Tunnel::new("Return", "Intake", "Lake", 10., Element::loss(0.06)),
    ];
    case.system.units[0].head.max = 120.;
    let problem = Problem::new(&case).unwrap();
    let schedule = problem
        .reconstruct(&Controls {
            commitment: vec![vec![true]],
            unit_flow: vec![vec![10.]],
            tunnel_opening: vec![vec![1.]; 2],
            ..Default::default()
        })
        .unwrap();
    // Mean reservoir level is 100 - 0.9 q. Both the physical power and
    // its lossless envelope increase up to the 10 m³/s capacity.
    let factor = 100. * 0.00981 * 0.9 * 10.;
    let exact = factor * (91. - 100. / 150.);
    assert!((schedule.objective - exact).abs() < 1e-4);
    let options = with_gap(0.01);
    let search = problem.search(&options).start(&schedule);
    let result = search.run().unwrap().reached(0.01);
    assert!(result.bound.upper_bound >= exact - 1e-5);
    assert!(result.bound.upper_bound <= factor * 91. + 1e-4);
}

#[test]
fn stored_energy_bounds_partial_load_over_unequal_steps() {
    let mut case = penstock_case();
    case.grid = vec![0., 0.5, 2.];
    case.prices = Series::on_grid(&case.grid, vec![100.; 2]);
    case.system.tunnels.clear();
    case.system.plants[0].source = "Lake".into();
    let lake = &mut case.system.reservoirs[0];
    lake.storage = Bounds::new(0., 36_000.);
    lake.initial_storage = lake.storage.max;
    lake.level = sloping(64., 0.001);
    let problem = Problem::new(&case).unwrap();
    let schedule = problem
        .reconstruct(&Controls {
            commitment: vec![vec![true; 2]],
            unit_flow: vec![vec![5.; 2]],
            ..Default::default()
        })
        .unwrap();
    // All water passes the turbine. Integral H(V) dV = 36,000 * 82,
    // regardless of how discharge is split between the two steps.
    let exact = 100. * 0.00981 * 0.9 * (36_000. / 3600.) * 82.;
    assert!((schedule.objective - exact).abs() < 1e-5);
    let options = with_gap(1e-5);
    let search = problem.search(&options).start(&schedule);
    let result = search.run().unwrap().reached(1e-5);
    assert!(result.bound.upper_bound >= exact - 1e-5);
    assert!(result.bound.upper_bound <= exact + 1e-3);
}

/// A small lake whose level falls markedly as it is used, a shared tunnel and
/// two unequal units, so that head, friction and starts all decide the plan.
fn shallow_lake_case() -> ScheduleCase {
    let unit = |name: &str, max: f64, best: f64| {
        let mut unit = Unit::new(
            name,
            "Plant",
            Bounds::new(0.4 * max, max),
            Bounds::new(0., 100.),
            Bounds::new(10., 200.),
            Efficiency::Quadratic {
                peak: 0.92,
                best_flow: best,
                flow_curvature: 0.15 / (best * best),
                best_head: 0.,
                head_curvature: 0.,
            },
        );
        unit.switching.startup_cost = 150.0.into();
        unit
    };
    let mut case = ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                storage: Bounds::new(0., 3e5),
                initial_storage: 2.4e5,
                water_value: 0.006,
                ..lake("Lake", sloping(60., 1.5e-4))
            }],
            boundaries: vec![sea(0.)],
            tunnels: vec![Tunnel::new(
                "Headrace",
                "Lake",
                "Intake",
                40.,
                Element::loss(0.01),
            )],
            plants: vec![Plant::new("Plant", "Intake", "Sea")],
            units: vec![unit("Large", 20., 16.), unit("Small", 12., 9.)],
            ..Default::default()
        },
        vec![0., 1., 2., 3.],
        vec![42., 60., 45.],
    );
    set_inflow(&mut case, "Lake", vec![4.; 3]);
    case
}

/// The highest income over every on/off plan, each solved by itself, and the
/// number of plans that can run.
fn best_of_all_plans(case: &ScheduleCase, options: &SolveOptions) -> (f64, usize) {
    let intervals = case.grid.len() - 1;
    let mut best = f64::NEG_INFINITY;
    let mut solved = 0;
    for plan in 0_u32..1 << (case.system.units.len() * intervals) {
        let mut fixed = case.clone();
        for (g, unit) in case.system.units.iter().enumerate() {
            let on = (0..intervals).map(|j| plan >> (g * intervals + j) & 1 == 1);
            prescribe(&mut fixed, &unit.name, on.collect());
        }
        if let Ok(solution) = Problem::new(&fixed).unwrap().solve(options) {
            best = best.max(solution.schedule.objective);
            solved += 1;
        }
    }
    (best, solved)
}

#[test]
fn no_commitment_exceeds_the_reported_bound() {
    let case = shallow_lake_case();
    let options = SolveOptions::default();
    let (best, solved) = best_of_all_plans(&case, &options);
    assert!(solved > 32, "only {solved} plans can run");
    for gap in [1e-2, 1e-4] {
        // The power envelopes of a complete plan can leave some gap.
        let result = Problem::new(&case)
            .unwrap()
            .solve(&SolveOptions {
                max_relative_gap: Some(gap),
                ..options.clone()
            })
            .unwrap();
        let bound = result.bound.expect("a finite bound");
        let (value, bound) = (bound.feasible_value, bound.upper_bound);
        assert!(bound >= best - 1e-5 * best, "{bound} below {best}");
        let allowed = gap.max(5e-3) + 1e-6;
        assert!(bound <= best * (1. + allowed), "{bound} far above {best}");
        assert!(value >= best - gap * best, "{value} against {best}");
    }
}

#[test]
fn a_plan_with_finer_steps_than_the_case_is_compared_on_both() {
    let case: ScheduleCase =
        serde_json::from_str(include_str!("../../examples/data/tabulated_cascade.json")).unwrap();
    // A thousandth of the default errors needs steps that the case lacks.
    let default = TimeAccuracy::default();
    let options = SolveOptions {
        time_accuracy: TimeAccuracy {
            absolute_storage: 1e-3 * default.absolute_storage,
            relative_storage: 1e-3 * default.relative_storage,
            level: 1e-3 * default.level,
            relative_objective: 1e-3 * default.relative_objective,
        },
        ..Default::default()
    };
    let problem = Problem::new(&case).unwrap();
    let report = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(1.),
            ..options.clone()
        })
        .unwrap();
    let schedule = report.schedule;
    let bound = report.bound.expect("a finite bound");
    assert!(schedule.grid.len() > case.grid.len());
    assert!(bound.upper_bound >= schedule.objective);
    let coarse = problem.reconstruct(&schedule.controls().unwrap());
    let value = bound.value_on_case_steps.unwrap();
    assert!((value - coarse.unwrap().objective).abs() < 1e-6 * value.abs());
    replay_finer(&problem, &schedule);
}

/// Two equal units at a lake with a constant level of 100 m and enough water
/// for one unit at full load during one hour. Each start costs 10.
fn equal_units_case() -> ScheduleCase {
    let unit = |name: &str| {
        let mut unit = Unit::new(
            name,
            "Plant",
            Bounds::new(4., 10.),
            Bounds::new(0., 20.),
            Bounds::new(100., 100.),
            Efficiency::constant(0.9),
        );
        unit.switching.startup_cost = 10.0.into();
        unit
    };
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                storage: Bounds::new(0., 1e5),
                initial_storage: 3.6e4,
                ..lake("Lake", flat(100.))
            }],
            boundaries: vec![sea(0.)],
            plants: vec![Plant::new("Plant", "Lake", "Sea")],
            units: vec![unit("First"), unit("Second")],
            ..Default::default()
        },
        vec![0., 1.],
        vec![100.],
    )
}

/// The search lets equal units start in one fixed order. A rule or a given
/// plan that concerns only the second one must still be possible.
#[test]
fn a_rule_for_one_of_two_equal_units_keeps_the_best_plan() {
    let options = SolveOptions::default();
    let full = 100. * 0.00981 * 100. * 0.9 * 10. - 10.;

    let free = equal_units_case();
    let problem = Problem::new(&free).unwrap();
    let plan = problem
        .reconstruct(&Controls {
            commitment: vec![vec![false], vec![true]],
            unit_flow: vec![vec![0.], vec![5.]],
            ..Default::default()
        })
        .unwrap();
    let fixed_units = SolveOptions {
        scope: BoundScope::ScheduleUnitCommitment,
        ..with_gap(0.)
    };
    let improved = problem.search(&fixed_units).start(&plan).run().unwrap();
    let bound = improved.bound.expect("a finite bound");
    assert!(bound.upper_bound >= full - 1e-4, "{bound:?}");
    assert!((improved.schedule.objective - full).abs() < 1e-4);

    let mut reserve = equal_units_case();
    let group = serde_json::json!({
        "name": "Reserve", "units": ["Second"], "down_requirement": 3., "response_hours": 0.25
    });
    reserve.reserve_groups = vec![serde_json::from_value(group).unwrap()];
    let mut flow = equal_units_case();
    let limit = serde_json::json!({
        "name": "Cooling", "quantity": { "flow": { "through": ["Second"] } }, "min": 4.
    });
    set_limits(&mut flow, vec![serde_json::from_value(limit).unwrap()]);
    for case in [reserve, flow] {
        let result = Problem::new(&case)
            .unwrap()
            .solve(&SolveOptions {
                max_relative_gap: Some(1e-4),
                ..options.clone()
            })
            .unwrap()
            .reached(1e-4);
        assert_eq!(result.schedule.commitment, [[false], [true]]);
        assert!((result.schedule.objective - full).abs() < 1e-4 * full);
    }
}

/// Two units of fixed discharge cannot both run without drawing a lake below
/// its lowest level, and the plans of the highest bounds exceed the limits.
#[test]
fn the_search_goes_on_until_a_plan_keeps_its_limits() {
    let lake = |name, elevation, start, slope, value| {
        serde_json::json!({
            "name": name, "initial_storage": start, "water_value": value,
            "storage": { "min": 0., "max": 2e5 },
            "level": {
                "kind": "polynomial", "elevation": elevation, "slope": slope,
                "reference_volume": 0., "curvature": 0.
            }
        })
    };
    let pipe = |name, source| {
        serde_json::json!({
            "name": name, "source": source, "target": "Intake",
            "capacity": 60., "passage": [{ "kind": "loss", "factor": 0.0028 }]
        })
    };
    let unit = |name| {
        serde_json::json!({
            "name": name, "plant": "Plant",
            "flow": { "min": 8.9, "max": 8.9 },
            "power": { "min": 0., "max": 20. },
            "head": { "min": 5., "max": 300. },
            "efficiency": {
                "kind": "quadratic", "peak": 0.9, "best_flow": 7.,
                "flow_curvature": 0.0019, "best_head": 0., "head_curvature": 0.
            },
            "switching": { "startup_cost": 73. },
            "history": { "on": { "times": [-1., 0.], "values": [1.] } }
        })
    };
    let mut case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1., 2., 3.],
        "prices": { "times": [0., 1., 2.], "values": [26., 22., 72.] },
        "system": {
            "reservoirs": [
                lake("Lake", 60., 4.5e4, 8.4e-5, 0.007),
                lake("Side", 69.2, 5.1e4, 1.3e-4, 0.01)
            ],
            "boundaries": [{ "name": "Sea", "head": 2. }],
            "tunnels": [pipe("Lake tunnel", "Lake"), pipe("Side tunnel", "Side")],
            "plants": [{ "name": "Plant", "source": "Intake", "target": "Sea" }],
            "units": [unit("First"), unit("Second")]
        }
    }))
    .unwrap();
    set_inflow(&mut case, "Lake", vec![10.5, 13., 2.4]);
    let result = Problem::new(&case)
        .unwrap()
        .solve(&with_gap(2.))
        .unwrap()
        .reached(2.);
    let best = best_of_all_plans(&case, &SolveOptions::default()).0;
    assert!(result.bound.upper_bound >= best - 1e-6 * best.abs());
}

/// Three equal units at a fixed discharge, of which one holds reserve. SCIP
/// once restarted on this case and reported a bound below the best plan.
#[test]
fn the_bound_covers_the_best_plan_of_a_plant_with_reserve() {
    let unit = |name: &str| {
        serde_json::json!({
            "name": name, "plant": "Plant",
            "flow": { "min": 14.3753, "max": 14.3753 },
            "power": { "min": 0., "max": 12.957 },
            "head": { "min": 5., "max": 300. },
            "efficiency": {
                "kind": "quadratic", "peak": 0.92, "best_flow": 10.,
                "flow_curvature": 0.00053, "best_head": 0., "head_curvature": 0.
            },
            "switching": { "startup_cost": 90. }
        })
    };
    let mut case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1., 2.],
        "prices": { "times": [0., 1.], "values": [71., 1.] },
        "reserve_groups": [{
            "name": "Reserve", "units": ["Second"], "down_requirement": 0.3,
            "response_hours": 0.2, "shortfall_cost": 80.
        }],
        "system": {
            "reservoirs": [{
                "name": "Lake", "initial_storage": 280_984.437_889_532_6,
                "water_value": 0.00792,
                "storage": { "min": 0., "max": 360_000. },
                "level": {
                    "kind": "polynomial", "elevation": 60., "slope": 3.7919e-5,
                    "reference_volume": 0., "curvature": 0.
                }
            }],
            "tunnels": [{
                "name": "Tunnel", "source": "Lake", "target": "Intake",
                "capacity": 60., "passage": [{ "kind": "loss", "factor": 0.0072 }]
            }],
            "boundaries": [{ "name": "Sea", "head": 0.2 }],
            "plants": [{ "name": "Plant", "source": "Intake", "target": "Sea" }],
            "units": [unit("First"), unit("Second"), unit("Third")]
        }
    }))
    .unwrap();
    set_inflow(&mut case, "Lake", vec![14., 3.]);
    let result = Problem::new(&case)
        .unwrap()
        .solve(&with_gap(1e-3))
        .unwrap()
        .reached(1e-3);
    let best = best_of_all_plans(&case, &SolveOptions::default()).0;
    assert!(result.bound.upper_bound >= best - 1e-6 * best.abs());
    assert!(result.schedule.objective >= best - 1e-3 * best.abs());
}

/// Emptying a lake through its bypass wastes more water than any better
/// schedule could earn back. The bypass may be large enough to do so, but
/// that must not loosen the bound.
#[test]
fn the_size_of_a_bypass_that_no_good_schedule_uses_does_not_loosen_the_bound() {
    let hours = 24;
    let gap = |capacity: f64| {
        let price = |t: i32| 40. + 15. * (f64::from(t) * 0.5).sin();
        let case: ScheduleCase = serde_json::from_value(serde_json::json!({
            "grid": (0..=hours).map(f64::from).collect::<Vec<_>>(),
            "prices": {
                "times": (0..hours).map(f64::from).collect::<Vec<_>>(),
                "values": (0..hours).map(price).collect::<Vec<_>>()
            },
            "system": {
                "reservoirs": [{
                    "name": "Lake", "initial_storage": 5e6, "water_value": 0.004, "inflow": 12.,
                    "storage": { "min": 0., "max": 1e7 },
                    "level": {
                        "kind": "polynomial", "elevation": 60., "slope": 4e-6,
                        "reference_volume": 0., "curvature": 0.
                    }
                }],
                "boundaries": [{ "name": "Sea", "head": 0. }],
                "plants": [{ "name": "Plant", "source": "Lake", "target": "Sea" }],
                "units": [{
                    "name": "Unit", "plant": "Plant",
                    "flow": { "min": 8., "max": 20. },
                    "power": { "min": 0., "max": 20. },
                    "head": { "min": 5., "max": 150. },
                    "efficiency": {
                        "kind": "quadratic", "peak": 0.92, "best_flow": 15.,
                        "flow_curvature": 0.001, "best_head": 0., "head_curvature": 0.
                    }
                }],
                "rivers": [{
                    "name": "Bypass", "source": "Lake", "target": "Sea",
                    "capacity": capacity,
                    "transport": { "kind": "fixed", "delay": 0. }
                }]
            }
        }))
        .unwrap();
        let problem = Problem::new(&case).unwrap();
        let schedule = problem.solve(&SolveOptions::default()).unwrap().schedule;
        problem
            .objective_bound(&schedule, BoundScope::ScheduleUnitCommitment, 1.)
            .unwrap()
            .relative_gap
    };
    let (narrow, wide) = (gap(1.), gap(2000.));
    assert!(wide < 1.2 * narrow + 1e-4, "{narrow} {wide}");
}

/// A lake `(name, elevation at half volume)` of 1 hm³ whose level rises 1 m
/// for every 20,000 m³.
fn steep_lake(name: &str, elevation: f64) -> serde_json::Value {
    serde_json::json!({
        "name": name, "initial_storage": 5e5, "water_value": 0.01,
        "storage": { "min": 0., "max": 1e6 },
        "level": {
            "kind": "polynomial", "elevation": elevation, "slope": 5e-5,
            "reference_volume": 5e5, "curvature": 0.
        }
    })
}

/// Lakes with one tunnel each to the intake of a plant. Each unit is given by
/// its name, least and greatest flow, and greatest power.
fn joined_case(
    lakes: &[(&str, f64)],
    units: &[(&str, f64, f64, f64)],
    grid: Vec<f64>,
    prices: Vec<f64>,
) -> ScheduleCase {
    let lake = |&(name, elevation): &(&str, f64)| steep_lake(name, elevation);
    let tunnel = |&(name, _): &(&str, f64)| {
        serde_json::json!({
            "name": format!("{name} tunnel"), "source": name, "target": "Intake",
            "capacity": 60., "passage": [{ "kind": "loss", "factor": 0.01 }]
        })
    };
    let unit = |&(name, least, most, power): &(&str, f64, f64, f64)| {
        serde_json::json!({
            "name": name, "plant": "Plant",
            "flow": { "min": least, "max": most },
            "power": { "min": 0., "max": power },
            "head": { "min": 5., "max": 300. },
            "efficiency": {
                "kind": "quadratic", "peak": 0.9, "best_flow": 15.,
                "flow_curvature": 0.001, "best_head": 0., "head_curvature": 0.
            }
        })
    };
    serde_json::from_value(serde_json::json!({
        "grid": grid,
        "prices": Series::on_grid(&grid, prices),
        "system": {
            "reservoirs": lakes.iter().map(lake).collect::<Vec<_>>(),
            "tunnels": lakes.iter().map(tunnel).collect::<Vec<_>>(),
            "boundaries": [{ "name": "Sea", "head": 0. }],
            "plants": [{ "name": "Plant", "source": "Intake", "target": "Sea" }],
            "units": units.iter().map(unit).collect::<Vec<_>>()
        }
    }))
    .unwrap()
}

/// A schedule can come with steps too coarse for the accuracy asked of the
/// solve. They are divided until they resolve it.
#[test]
fn a_bound_divides_the_steps_that_are_too_coarse_for_its_accuracy() {
    let case = joined_case(
        &[("High", 110.), ("Low", 95.)],
        &[("Unit", 5., 20., 30.)],
        vec![0., 4., 8.],
        vec![50.; 2],
    );
    let problem = Problem::new(&case).unwrap();
    let mut options = SolveOptions::default();
    let coarse = problem.solve(&options).unwrap().schedule;
    let accuracy = &mut options.time_accuracy;
    accuracy.absolute_storage *= 0.05;
    accuracy.relative_storage *= 0.05;
    accuracy.level *= 0.05;
    let (_, error) = problem.validate_replay(&coarse, accuracy).unwrap();
    assert!(!error.converged());
    let fixed_units = SolveOptions {
        max_relative_gap: Some(0.),
        scope: BoundScope::ScheduleUnitCommitment,
        ..options.clone()
    };
    let search = problem.search(&fixed_units).start(&coarse);
    let result = search.run().unwrap();
    let refined = result.schedule;
    assert!(refined.grid.len() > coarse.grid.len());
    let accuracy = &options.time_accuracy;
    let (fine, error) = problem.validate_replay(&refined, accuracy).unwrap();
    assert!(fine.validation.feasible && error.converged());
}

/// At its least flow the large unit gives 8 MW, more than its generator takes,
/// unless the intake lies far below the lakes. The tunnels have the capacity
/// to lose that much head, but the units never draw enough water for it.
#[test]
fn the_bound_uses_the_head_that_balances_an_intake() {
    let case = joined_case(
        &[("High", 110.), ("Low", 100.)],
        &[("Large", 10., 20., 6.5), ("Small", 2., 6., 20.)],
        vec![0., 1., 2.],
        vec![50.; 2],
    );
    let problem = Problem::new(&case).unwrap();
    let options = SolveOptions::default();
    let result = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(1.),
            ..options.clone()
        })
        .unwrap()
        .reached(1.);
    assert!(!result.schedule.commitment[0].contains(&true));
}

/// Two lakes at the same level rest while the unit is idle, and one step per
/// interval resolves that. A running unit draws them down unequally and needs
/// finer steps, which must not rule out its plan.
#[test]
fn a_better_plan_may_need_finer_steps_than_the_known_one() {
    let mut case = joined_case(
        &[("Near", 100.), ("Far", 100.)],
        &[("Unit", 5., 20., 30.)],
        vec![0., 4., 8.],
        vec![50.; 2],
    );
    case.system.tunnels[1].passage = Element::loss(0.04).into();
    let problem = Problem::new(&case).unwrap();
    let idle = Controls {
        commitment: vec![vec![false; 2]],
        unit_flow: vec![vec![0.; 2]],
        tunnel_opening: vec![vec![1.; 2]; 2],
        ..Default::default()
    };
    let idle = problem.reconstruct(&idle).unwrap();
    let options = with_gap(0.01);
    let search = problem.search(&options).start(&idle);
    let better = search.run().unwrap().reached(0.01).schedule;
    assert!(better.commitment[0].iter().all(|&on| on));
    assert!(better.grid.len() > idle.grid.len());
}

/// Lowering its power on request, a unit must stay above its least flow. That
/// is hardest at the end of the hour, when the lake is lowest, and any plan
/// that just meets it on coarse steps misses it on finer ones.
#[test]
fn a_reserve_lasts_until_the_end_of_the_hour() {
    let mut case = joined_case(
        &[("Lake", 100.)],
        &[("Unit", 4.5, 10., 11.)],
        vec![0., 1., 2., 3.],
        vec![1., 50., 40.],
    );
    case.reserve_groups = serde_json::from_value(serde_json::json!([{
        "name": "Reserve", "units": ["Unit"], "down_requirement": 0.45,
        "response_hours": 0.25, "shortfall_cost": 1000.
    }]))
    .unwrap();
    let options = SolveOptions::default();
    let problem = Problem::new(&case).unwrap();
    // The next plan earns 416 less than nothing, this one 148.
    let schedule = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.1),
            ..options.clone()
        })
        .unwrap()
        .reached(0.1)
        .schedule;
    assert!(schedule.reserves.as_ref().unwrap().shortfall_cost < 1e-6);
}

fn hourly(hours: u8, price: impl Fn(f64) -> f64) -> (Vec<f64>, Series) {
    let grid: Vec<_> = (0..=hours).map(f64::from).collect();
    let prices = (0..hours).map(|t| price(f64::from(t))).collect();
    (grid.clone(), Series::on_grid(&grid, prices))
}

/// Water needs three hours to the forebay, which holds what its unit takes in
/// 22 seconds. Every plan must balance the two almost exactly.
#[test]
fn a_tiny_forebay_below_a_slow_river_gets_a_schedule() {
    let text = include_str!("../../examples/data/cascade.json");
    let mut case: ScheduleCase = serde_json::from_str(text).unwrap();
    for river in &mut case.system.rivers {
        river.transport = RiverTransport::Fixed { delay: 1. };
    }
    (case.grid, case.prices) = hourly(72, |t| {
        let angle = std::f64::consts::PI * t / 12.;
        60. + 45. * (angle - 2. * std::f64::consts::FRAC_PI_3).sin() + 12. * (2. * angle).sin()
    });
    case.system.reservoirs[0].inflow = 9.0.into();
    case.system.reservoirs[1].inflow = 6.0.into();
    // The search goes on after the gap is met, so the limit is what ends it.
    let options = SolveOptions {
        time_limit: 10.,
        ..Default::default()
    };
    let problem = Problem::new(&case).unwrap();
    problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.03),
            ..options.clone()
        })
        .unwrap()
        .reached(0.03);
}

/// Water needs half an hour to the pond, and decisions last an hour. Stopping
/// the upper unit from its least flow leaves the pond short of 14,400 m³,
/// more than it holds, so the unit cannot pause. It can only stop for good when
/// the lower unit is about to stop too. Nothing in a single hour shows this.
#[test]
fn a_pond_too_small_for_a_pause_keeps_the_unit_above_it_running() {
    let (grid, prices) = hourly(48, |t| {
        45. + 25. * (std::f64::consts::PI * (t - 8.) / 12.).sin()
    });
    let mut lake = steep_lake("Lake", 200.);
    lake["inflow"] = 10.0.into();
    let mut pond = steep_lake("Pond", 100.);
    pond["initial_storage"] = 5000.0.into();
    pond["storage"]["max"] = 10000.0.into();
    pond["level"]["reference_volume"] = 5000.0.into();
    let unit = |name: &str, least: f64| {
        serde_json::json!({
            "name": name, "plant": name,
            "flow": { "min": least, "max": 30. }, "power": { "min": 0., "max": 60. },
            "head": { "min": 50., "max": 150. },
            "efficiency": {
                "kind": "quadratic", "peak": 0.9, "best_flow": 24.,
                "flow_curvature": 0.0004, "best_head": 0., "head_curvature": 0.
            },
            "history": { "on": { "times": [-1., 0.], "values": [1] } },
            "switching": { "startup_cost": 100. }
        })
    };
    let case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": grid, "prices": prices,
        "system": {
            "reservoirs": [lake, pond],
            "boundaries": [{ "name": "Tailwater", "head": 100. }, { "name": "Sea", "head": 0. }],
            "plants": [
                { "name": "Upper", "source": "Lake", "target": "Tailwater",
                  "discharge_river": "River" },
                { "name": "Lower", "source": "Pond", "target": "Sea" }
            ],
            "units": [unit("Upper", 8.), unit("Lower", 5.)],
            "rivers": [{
                "name": "River", "source": "Outfall", "target": "Pond", "capacity": 40.,
                "transport": { "kind": "fixed", "delay": 0.5 },
                "history": { "times": [-4., 0.], "values": [10.] }
            }]
        }
    }))
    .unwrap();
    let options = SolveOptions::default();
    let problem = Problem::new(&case).unwrap();
    let schedule = problem
        .solve(&SolveOptions {
            max_relative_gap: Some(0.25),
            ..options.clone()
        })
        .unwrap()
        .reached(0.25)
        .schedule;
    let on = &schedule.commitment[0];
    assert!(on[..46].iter().all(|&on| on));
    assert!(on.is_sorted_by(|before, after| before >= after));
}

/// Over several days the bound comes from searches of single days, which a
/// price of the stored water joins. The second day pays more, and its hours
/// suffice to use the whole lake, so all water should wait for it.
#[test]
fn single_days_bound_the_income_of_two() {
    let mut case = penstock_case();
    case.grid = vec![0., 12., 24., 36., 48.];
    case.prices = Series::on_grid(&case.grid, vec![80., 80., 100., 100.]);
    case.system.tunnels.clear();
    case.system.plants[0].source = "Lake".into();
    let lake = &mut case.system.reservoirs[0];
    lake.storage = Bounds::new(0., 432_000.);
    lake.initial_storage = lake.storage.max;
    lake.level = sloping(64., 36. / 432_000.);
    let problem = Problem::new(&case).unwrap();
    let income = |flow: Vec<f64>| {
        let controls = Controls {
            commitment: vec![vec![true; 4]],
            unit_flow: vec![flow],
            ..Default::default()
        };
        problem.reconstruct(&controls).unwrap()
    };
    // The mean head over the whole lake is 82 m.
    let exact = 100. * 0.00981 * 0.9 * (432_000. / 3600.) * 82.;
    let best = income(vec![0., 0., 5., 5.]);
    assert!((best.objective - exact).abs() < 1e-5 * exact);
    // Compared with a worse schedule, a bound that is too low would show.
    let worse = income(vec![2.5; 4]);
    assert!(worse.objective < 0.95 * exact);
    let bound = problem
        .objective_bound(&worse, BoundScope::Case, 5.)
        .unwrap();
    assert!(bound.upper_bound >= exact * (1. - 1e-6), "{bound:?}");
    assert!(bound.upper_bound <= exact * (1. + 1e-3), "{bound:?}");
}

/// A river below the plant needs 3 m³/s, which a running unit releases and a
/// bypass must supply while it stands still. Running costs `4 (40 − 0.8829 p)`
/// per hour more in water than it earns, and the bypass costs 3 · 40, so every
/// hour has its own best choice. Running for part of an hour would seem better.
#[test]
fn a_least_river_flow_is_met_by_a_whole_unit_or_a_bypass() {
    let hours = 48;
    let (grid, prices) = hourly(hours, |t| 11. + (1.7 * t).sin());
    let price = prices.clone();
    let mut case = penstock_case();
    case.grid = grid;
    case.prices = prices;
    case.system.tunnels.clear();
    case.system.plants[0].source = "Lake".into();
    case.system.units[0].flow.min = 4.;
    let lake = &mut case.system.reservoirs[0];
    lake.storage = Bounds::new(0., 800_000.);
    lake.initial_storage = lake.storage.max;
    lake.water_value = 40. / 3600.;
    case.system.rivers = vec![river("Bypass", "Lake", "Sea", 10.)];
    case.limits = vec![Limit::new("River", Quantity::flows(["Unit", "Bypass"])).min(3.)];
    let running = |t: usize| 4. * (40. - 0.8829 * price.at(t as f64).unwrap()) < 120.;
    let on: Vec<bool> = (0..usize::from(hours)).map(running).collect();
    assert!(on.iter().any(|&on| on) && !on.iter().all(|&on| on));
    let problem = Problem::new(&case).unwrap();
    let schedule = |on: &[bool]| {
        let choose = |yes: f64, no: f64| on.iter().map(|&on| if on { yes } else { no }).collect();
        let controls = Controls {
            commitment: vec![on.to_vec()],
            unit_flow: vec![choose(4., 0.)],
            river_withdrawal: vec![choose(0., 3.)],
            ..Default::default()
        };
        problem.reconstruct(&controls).unwrap()
    };
    let exact = schedule(&on).objective;
    // Compared with a worse schedule, a bound that is too low would show.
    let worse = schedule(&vec![false; on.len()]);
    assert!(worse.objective < exact - 20., "{exact}");
    let bound = problem
        .objective_bound(&worse, BoundScope::Case, 5.)
        .unwrap();
    assert!(bound.upper_bound >= exact - 0.01, "{exact} {bound:?}");
    assert!(bound.upper_bound <= exact + 1., "{exact} {bound:?}");
}

/// Two machines share a tunnel and discharge at least 8 m³/s, which costs
/// 0.2 · 8² = 12.8 m of head. An hour earns `q (0.8829 p (1 − 0.002 q²) − 70)`
/// from one machine, so it pays above a price of 90.9 only. Half a machine with
/// half the flow would lose a quarter of that head and pay from 82.
#[test]
fn a_tunnel_carries_the_least_flow_of_a_machine_or_none() {
    let hours = 48;
    let (grid, prices) = hourly(hours, |t| 88. + 8. * (1.7 * t).sin());
    let price = prices.clone();
    let mut case = penstock_case();
    case.grid = grid;
    case.prices = prices;
    let lake = &mut case.system.reservoirs[0];
    lake.storage = Bounds::new(0., 4_000_000.);
    lake.initial_storage = lake.storage.max;
    lake.water_value = 70. / 3600.;
    case.system.units[0].flow.min = 8.;
    let mut second = case.system.units[0].clone();
    (second.name, second.plant) = ("Second unit".into(), "Second plant".into());
    case.system.units.push(second);
    let plant = Plant::new("Second plant", "Intake", "Sea");
    case.system.plants.push(plant);
    let income = |t: usize| 8. * (0.8829 * price.at(t as f64).unwrap() * 0.872 - 70.);
    let on: Vec<bool> = (0..usize::from(hours)).map(|t| income(t) > 0.).collect();
    assert!(on.iter().any(|&on| on) && !on.iter().all(|&on| on));
    let problem = Problem::new(&case).unwrap();
    let schedule = |on: &[bool]| {
        let off = vec![false; on.len()];
        let flow = on.iter().map(|&on| if on { 8. } else { 0. }).collect();
        let controls = Controls {
            commitment: vec![on.to_vec(), off],
            unit_flow: vec![flow, vec![0.; on.len()]],
            tunnel_opening: vec![vec![1.; on.len()]],
            ..Default::default()
        };
        problem.reconstruct(&controls).unwrap()
    };
    // Compared with a worse schedule, a bound that is too low would show.
    let worse = schedule(&vec![false; on.len()]);
    let exact = worse.objective + (0..on.len()).map(|t| income(t).max(0.)).sum::<f64>();
    assert!((schedule(&on).objective - exact).abs() < 0.01, "{exact}");
    assert!(worse.objective < exact - 20., "{exact}");
    let bound = problem
        .objective_bound(&worse, BoundScope::Case, 5.)
        .unwrap();
    assert!(bound.upper_bound >= exact - 0.01, "{exact} {bound:?}");
    assert!(bound.upper_bound <= exact + 1., "{exact} {bound:?}");
}
