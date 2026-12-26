use openshop::*;
use std::collections::BTreeMap;
fn case() -> ScheduleCase {
    ScheduleCase {
        commitment: BTreeMap::from([("Unit".into(), vec![true; 2])]),
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![Reservoir {
                    inflow: Default::default(),
                    name: "Lake".into(),
                    storage: Bounds::new(0., 1e6),
                    initial_storage: 5e5,
                    level: StorageCurve::Polynomial {
                        reference_volume: 0.,
                        elevation: 50.,
                        slope: 1e-4,
                        curvature: 0.,
                    },
                    water_value: 0.,
                    history: Default::default(),
                }],
                boundaries: vec![Boundary {
                    name: "Sea".into(),
                    head: 0.0.into(),
                }],
                plants: vec![Plant::new("Station", "Lake", "Sea")],
                units: vec![Unit::new(
                    "Unit",
                    "Station",
                    Bounds::new(1., 20.),
                    Bounds::new(0., 30.),
                    Bounds::new(1., 200.),
                    Efficiency::constant(0.9),
                )],
                ..Default::default()
            },
            vec![0., 1., 3.],
            vec![100., 10.],
        )
    }
}
fn range(start: f64, end: f64, most: f64) -> Limit {
    Limit::new("Level range", Quantity::level("Lake"))
        .measure(Measure::Range)
        .between(start, end)
        .max(most)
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
fn level_ranges_constrain_polynomial_and_tabulated_surfaces() {
    for table in [false, true] {
        let mut c = case();
        if table {
            c.system.reservoirs[0].level = StorageCurve::Table(
                TableCurve::new(vec![0., 5e5, 1e6], vec![50., 100., 150.]).unwrap(),
            );
        }
        c.limits.push(range(0., 3., 3.));
        let s = solve(&c);
        assert!(s.validation.feasible, "{:?}", s.validation);
        assert!((s.storage[0][2] - 470000.).abs() < 0.1);
        assert!((s.unit_flow[0][0] - 19. / 3.).abs() < 1e-4);
    }
}
#[test]
fn a_zero_level_range_keeps_inflow_and_discharge_balanced() {
    let mut c = case();
    crate::set_inflow(&mut c, "Lake", vec![4., 0.]);
    c.limits.push(range(0., 1., 0.));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_flow[0][0] - 4.).abs() < 1e-5);
    assert!((s.unit_flow[0][1] - 20.).abs() < 1e-5);
}
#[test]
fn level_window_history_interpolates_storage_at_the_window_start() {
    let mut c = case();
    c.system.reservoirs[0].history = History::line(vec![-1., 0.], &[520000., 500000.]);
    c.limits.push(range(-0.5, 1., 2.));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.unit_flow[0][0] - 25. / 9.).abs() < 1e-4);
    c.limits[0] = range(-0.5, 1., 0.5);
    assert!(SchedulingProblem::new(&c).is_err());
}
#[test]
fn a_level_window_extending_past_the_horizon_constrains_its_known_prefix() {
    let mut c = case();
    c.limits.push(range(0., 10., 2.));
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.storage[0][2] - 480000.).abs() < 0.1);
}
#[test]
fn identical_endpoint_levels_cannot_hide_an_interior_river_pulse() {
    let mut c = case();
    c.grid = vec![0., 1.];
    c.prices = Series::on_grid(&c.grid, vec![10.]);
    c.commitment.insert("Unit".into(), vec![true]);
    let r = &mut c.system.reservoirs[0];
    r.storage = Bounds::new(0., 2000.);
    r.initial_storage = 500.;
    r.level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 95.,
        slope: 0.01,
        curvature: 0.,
    };
    c.limits.push(range(0., 1., 7.));
    c.system.units[0].flow = Bounds::new(0.1, 1.);
    c.limits
        .push(Limit::new("Plan", Quantity::flow("Unit")).equal(0.3));
    c.system.rivers.push(River {
        passage: None,
        operation: Default::default(),
        name: "Pulse".into(),
        source: "Upstream".into(),
        target: "Lake".into(),
        capacity: 2.,
        transport: RiverTransport::Fixed { delay: 0.5 },
        allocation: 1.,
        inflow: 0.1.into(),
        water_value: 0.,
        gate: Bounds::new(0., 1.),
        history: openshop::History::steps(vec![-0.5, -0.25, 0.], vec![1., 0.]),
    });
    let s = solve(&c);
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.storage[0][0] - s.storage[0][1]).abs() < 1e-4);
    c.limits[0] = range(0., 1., 6.);
    assert!(!solve(&c).validation.feasible);
}
#[test]
fn level_windows_require_complete_history_and_represented_endpoints() {
    let mut c = case();
    c.limits.push(range(-1., 1., 3.));
    assert!(SchedulingProblem::new(&c).is_err());
    c.limits[0] = range(0.25, 1., 3.);
    assert!(SchedulingProblem::new(&c).is_err());
}
