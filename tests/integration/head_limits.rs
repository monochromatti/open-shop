use openshop::*;
use std::collections::BTreeMap;
fn case() -> ScheduleCase {
    let mut unit = Unit::new(
        "Unit",
        "Station",
        Bounds::new(1., 20.),
        Bounds::new(0., 30.),
        Bounds::new(1., 150.),
        Efficiency::constant(0.9),
    );
    unit.loss_factor = 0.01;
    ScheduleCase {
        commitment: BTreeMap::from([("Unit".into(), vec![true])]),
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![Reservoir {
                    inflow: Default::default(),
                    name: "Lake".into(),
                    storage: Bounds::new(0., 1e6),
                    initial_storage: 5e5,
                    level: StorageCurve::Polynomial {
                        reference_volume: 0.,
                        elevation: 90.,
                        slope: 1e-4,
                        curvature: 0.,
                    },
                    water_value: 0.,
                    history: Default::default(),
                }],
                boundaries: vec![Boundary {
                    name: "Sea".into(),
                    head: 20.0.into(),
                }],
                plants: vec![Plant::new("Station", "Lake", "Sea")],
                units: vec![unit],
                ..Default::default()
            },
            vec![0., 1.],
            vec![100.],
        )
    }
}
fn gross_head() -> Limit {
    Limit::new("Gross head", Quantity::head("Lake", "Sea"))
}
fn solve(c: &ScheduleCase) -> Schedule {
    SchedulingProblem::new(c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        })
        .unwrap()
}
#[test]
fn running_gross_head_uses_surface_levels_before_machine_losses() {
    let mut c = case();
    c.limits.push(gross_head().min(118.).while_running("Unit"));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_flow[0][0] - 100. / 9.).abs() < 1e-4);
    assert!((s.head[0][0] - s.head[1][0] - 118.).abs() < 1e-5);
    assert!(s.unit_head[0][0] < 117.);
}
#[test]
fn startup_head_uses_the_actual_starting_surface_instead_of_the_interval_mean() {
    for table in [false, true] {
        let mut c = case();
        if table {
            c.system.reservoirs[0].level = StorageCurve::Table(
                TableCurve::new(vec![0., 5e5, 1e6], vec![90., 140., 190.]).unwrap(),
            );
        }
        c.limits.push(gross_head().min(120.).when_starting("Unit"));
        let s = solve(&c);
        assert!(s.validation.feasible, "{:?}", s.validation);
        assert!(s.unit_flow[0][0] > 19.99);
        assert!(s.head[0][0] - s.head[1][0] < 120.);
        c.limits[0].min = Some(120.1.into());
        assert!(!solve(&c).validation.feasible);
    }
}
#[test]
fn a_head_limit_may_refer_to_other_levels_than_those_of_the_machine() {
    let mut c = case();
    c.system.boundaries.push(Boundary {
        name: "UpperGauge".into(),
        head: 150.0.into(),
    });
    let limit = |from: &str| {
        Limit::new("Gauge", Quantity::head(from, "Sea"))
            .min(129.)
            .max(131.)
            .while_running("Unit")
    };
    c.limits.push(limit("UpperGauge"));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.unit_flow[0][0] > 19.99);
    c.limits[0] = limit("Unknown");
    assert!(SchedulingProblem::new(&c).is_err());
}
#[test]
fn minimum_efficiency_restricts_dispatch_instead_of_clipping_the_curve() {
    let mut c = case();
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 120.,
        slope: 0.,
        curvature: 0.,
    };
    let u = &mut c.system.units[0];
    u.loss_factor = 0.;
    u.minimum_efficiency = 0.88;
    u.efficiency = Efficiency::Quadratic {
        peak: 0.9,
        best_flow: 10.,
        flow_curvature: 0.0008,
        best_head: 100.,
        head_curvature: 0.,
    };
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_flow[0][0] - 15.).abs() < 1e-4);
    assert!(
        (c.system.units[0]
            .efficiency
            .value(s.unit_flow[0][0], s.unit_head[0][0])
            .unwrap()
            - 0.88)
            .abs()
            < 1e-7
    );
}
#[test]
fn changing_gross_head_limits_control_commitment() {
    let mut c = case();
    c.commitment.clear();
    c.grid = vec![0., 1., 2.];
    c.prices = Series::on_grid(&c.grid, vec![100.; 2]);
    c.limits.push(
        gross_head()
            .min(Series::steps(vec![0., 1.], vec![121., 100.]))
            .while_running("Unit"),
    );
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert_eq!(s.commitment[0], vec![false, true]);
}

#[test]
fn head_dependent_flow_limits_can_exclude_part_of_a_units_declared_head_range() {
    let mut c = case();
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 140.,
        slope: 0.,
        curvature: 0.,
    };
    let u = &mut c.system.units[0];
    u.flow = Bounds::new(5., 20.);
    u.efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![100., 120.],
            vec![TableCurve::new(vec![5., 20.], vec![0.8, 0.9]).unwrap(); 2],
            vec![Bounds::new(20., 20.), Bounds::new(5., 20.)],
            TurbineOptions {
                head_extrapolation: Extrapolation::Linear,
                ..Default::default()
            },
        )
        .unwrap(),
    );
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_flow[0][0] - 20.).abs() < 1e-4);
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 100.,
        slope: 0.,
        curvature: 0.,
    };
    assert!(!solve(&c).validation.feasible);
}
#[test]
fn efficiency_bounds_exclude_nonphysical_extrapolated_points_without_rejecting_the_table() {
    let mut c = case();
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 420.,
        slope: 0.,
        curvature: 0.,
    };
    let u = &mut c.system.units[0];
    u.flow = Bounds::new(1., 10.);
    u.head = Bounds::new(100., 400.);
    u.loss_factor = 0.;
    u.efficiency = Efficiency::Table(
        TurbineTable::new(
            vec![100., 200.],
            vec![
                TableCurve::new(vec![0., 5., 10.], vec![0.7, 0.9, 0.7]).unwrap(),
                TableCurve::new(vec![0., 5., 10.], vec![0.6, 0.95, 0.6]).unwrap(),
            ],
            vec![Bounds::new(0., 10.); 2],
            TurbineOptions {
                interpolation: DischargeInterpolation::Pchip,
                head_extrapolation: Extrapolation::Linear,
                ..Default::default()
            },
        )
        .unwrap(),
    );
    let plan = |flow: f64| Limit::new("Plan", Quantity::flow("Unit")).equal(flow);
    c.limits.push(plan(5.));
    // The prescribed operating point is outside the physical efficiency
    // range. Test the restriction without a time-limited infeasible NLP.
    let problem = SchedulingProblem::new(&c).unwrap();
    let invalid = problem
        .reconstruct(&Controls {
            reserve_capacity: None,
            head_guess: None,
            commitment: vec![vec![true]],
            unit_flow: vec![vec![5.]],
            river_opening: vec![],
            tunnel_opening: vec![],
        })
        .unwrap();
    assert!(!invalid.validation.feasible);
    c.limits[0] = plan(10.);
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_power[0][0] - 15.696).abs() < 1e-4);
}
