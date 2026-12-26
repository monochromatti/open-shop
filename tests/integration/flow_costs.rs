//! Prices of released water, of changes and of deviations from flow targets.
use openshop::*;

fn lake(name: &str, head: f64, volume: f64, value: f64) -> Reservoir {
    Reservoir {
        inflow: Default::default(),
        name: name.into(),
        storage: Bounds::new(0., 1e6),
        initial_storage: volume,
        level: StorageCurve::Polynomial {
            reference_volume: 0.,
            elevation: head,
            slope: 0.,
            curvature: 0.,
        },
        water_value: value,
        history: Default::default(),
    }
}
fn reach(name: &str) -> River {
    River {
        passage: None,
        minimum_flow: 0.,
        gate: None,
        switching: Default::default(),
        name: name.into(),
        source: "Lake".into(),
        target: "Sea".into(),
        capacity: 10.,
        transport: RiverTransport::Fixed { delay: 0. },
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: Default::default(),
    }
}
/// Every released cubic metre costs `price`.
fn charge(name: &str, price: f64) -> Limit {
    Limit::new(format!("{name} use"), Quantity::flow(name)).max(LimitValue::priced(0., price))
}
/// A valued lake that must release 5 m³/s in total through rivers A and B.
fn routes(grid: Vec<f64>, cost_a: f64, cost_b: f64) -> ScheduleCase {
    let n = grid.len() - 1;
    ScheduleCase {
        limits: vec![
            Limit::new("Release", Quantity::flows(["A", "B"])).min(5.),
            charge("A", cost_a),
            charge("B", cost_b),
        ],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![lake("Lake", 100., 5e5, 0.001)],
                boundaries: vec![Boundary {
                    name: "Sea".into(),
                    head: 0.0.into(),
                }],
                rivers: vec![reach("A"), reach("B")],
                ..Default::default()
            },
            grid,
            vec![0.; n],
        )
    }
}
fn solve(c: &ScheduleCase) -> Schedule {
    let s = SchedulingProblem::new(c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        })
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    s
}

#[test]
fn usage_cost_charges_released_volume_not_rate_changes() {
    // 36000 m³ through A at 0.002 per m³ cost 72.
    for grid in [vec![0., 2.], vec![0., 0.5, 2.]] {
        let mut c = routes(grid, 0.002, 0.1);
        c.system.rivers[0].history = History::steps(vec![-1., 0.], vec![5.]);
        c.limits.push(
            Limit::new("A change", Quantity::flow("A"))
                .measure(Measure::Change)
                .equal(LimitValue::priced(0., 7.)),
        );
        let s = solve(&c);
        let problem = SchedulingProblem::new(&c).unwrap();
        let parts = problem.objective_components(&s).unwrap();
        assert!(s.river_release[0].iter().all(|q| (q - 5.).abs() < 1e-6));
        assert!((s.limits[1].cost - 72.).abs() < 1e-5);
        assert!(s.limits[3].cost.abs() < 1e-5);
        assert!((parts.limit_cost - 72.).abs() < 1e-5);
        assert!((parts.total() - s.objective).abs() < 1e-6);
        // Lost water value 0.001 · 36000 m³ plus the charge.
        assert!((s.objective + 36. + 72.).abs() < 1e-4);
    }
}

#[test]
fn the_cheaper_route_carries_the_required_release() {
    let a = solve(&routes(vec![0., 1.], 0.001, 0.002));
    assert!((a.river_release[0][0] - 5.).abs() < 1e-6 && a.river_release[1][0].abs() < 1e-6);
    let b = solve(&routes(vec![0., 1.], 0.002, 0.001));
    assert!(b.river_release[0][0].abs() < 1e-6 && (b.river_release[1][0] - 5.).abs() < 1e-6);
    let mut c = routes(vec![0., 1.], 0.001, 0.002);
    c.limits[1] = charge("A", -1.);
    assert!(SchedulingProblem::new(&c).is_err());
}

/// A closed tunnel between two lakes with a 6 m³/s floor on its observed flow.
fn closed_tunnel(allowance: f64) -> ScheduleCase {
    let mut link = Tunnel::new("Link", "Upper", "Lower", 10., 5.);
    link.gate = Some(Gate::fixed(0.));
    ScheduleCase {
        limits: vec![
            Limit::new("Tunnel minimum", Quantity::flow("Link"))
                .between(0., 2.)
                .min(LimitValue::priced(6., 0.001).within(allowance)),
        ],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![lake("Upper", 100., 5e5, 0.), lake("Lower", 20., 1e5, 0.)],
                tunnels: vec![link],
                ..Default::default()
            },
            vec![0., 1., 2.],
            vec![0.; 2],
        )
    }
}

#[test]
fn a_priced_tunnel_floor_charges_the_shortfall_without_moving_water() {
    let c = closed_tunnel(6.);
    let s = solve(&c);
    // The gate stays shut: no flow and no storage change.
    assert!(s.tunnel_flow[0].iter().all(|q| q.abs() < 1e-9));
    assert!((s.storage[0].last().unwrap() - 5e5).abs() < 1e-6);
    assert!((s.storage[1].last().unwrap() - 1e5).abs() < 1e-6);
    // Missing 6 m³/s over 2 h is 43 200 m³ at 0.001 per m³.
    assert_eq!(s.limits.len(), 1);
    assert!((s.limits[0].deviations[0] + 6.).abs() < 1e-6);
    assert!((s.limits[0].cost - 43.2).abs() < 1e-6);
    assert!((s.objective + 43.2).abs() < 1e-6);
    let parts = SchedulingProblem::new(&c)
        .unwrap()
        .objective_components(&s)
        .unwrap();
    assert!((parts.limit_cost - 43.2).abs() < 1e-6);
    // The components recompute the observed flow instead of trusting the report.
    let mut reported = s.clone();
    reported.limits[0].values = vec![6.];
    let parts = SchedulingProblem::new(&c)
        .unwrap()
        .objective_components(&reported)
        .unwrap();
    assert!((parts.limit_cost - 43.2).abs() < 1e-6);
    // A smaller allowance than the shortfall cannot be met with a shut gate.
    let s = SchedulingProblem::new(&closed_tunnel(3.))
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        });
    assert!(s.is_err() || !s.unwrap().validation.feasible);
}

#[test]
fn an_open_tunnel_meets_its_priced_floor_when_water_is_cheap() {
    let mut c = closed_tunnel(6.);
    c.system.tunnels[0].gate = Some(Gate::positions([0., 1.]));
    c.limits[0].min = Some(LimitValue::priced(3., 0.001));
    let s = solve(&c);
    // Full opening passes 4 m³/s, above the 3 m³/s floor: no penalty.
    assert!(s.tunnel_flow[0].iter().all(|q| (q - 4.).abs() < 1e-6));
    assert!(s.limits[0].cost.abs() < 1e-9);
}
