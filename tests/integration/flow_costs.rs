//! Priced routed water usage and priced deviations from named flow targets.
use openshop::*;
use std::collections::BTreeMap;

fn lake(name: &str, head: f64, volume: f64, value: f64) -> Reservoir {
    Reservoir {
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
        operation: Default::default(),
    }
}
fn reach(name: &str, cost: f64) -> River {
    River {
        operation: RiverOperation {
            flow_cost: cost,
            ..Default::default()
        },
        name: name.into(),
        source: "Lake".into(),
        target: "Sea".into(),
        law: RiverLaw::Controlled,
        gate: Bounds::new(0., 1.),
        capacity: 10.,
        transport: RiverTransport::Fixed { delay: 0. },
        allocation: 1.,
        inflow: 0.,
        water_value: 0.,
        history_grid: vec![],
        history_release: vec![],
        history_bernstein: vec![],
    }
}
/// A valued lake that must release 5 m³/s in total through rivers A and B.
fn routes(grid: Vec<f64>, cost_a: f64, cost_b: f64) -> ScheduleCase {
    let mut gauge = FlowRequirement::new("Release");
    gauge.rivers = vec!["A".into(), "B".into()];
    gauge.min_flow = 5.;
    let n = grid.len() - 1;
    ScheduleCase {
        terminal_values: vec![],
        soft_constraints: vec![],
        reserve_groups: vec![],
        flow_requirements: vec![gauge],
        transport_substeps: 1,
        operations: vec![],
        system: HydroSystem {
            reservoirs: vec![lake("Lake", 100., 5e5, 0.001)],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
            rivers: vec![reach("A", cost_a), reach("B", cost_b)],
            ..Default::default()
        },
        grid,
        prices: vec![0.; n],
        inflows: BTreeMap::new(),
        commitment: BTreeMap::new(),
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
    // 5 m³/s for 2 h through A at 3 currency per (m³/s)·h: 3 · 5 · 2 = 30.
    for grid in [vec![0., 2.], vec![0., 0.5, 2.]] {
        let mut c = routes(grid, 3., 100.);
        c.system.rivers[0].operation.initial_release = Some(5.);
        c.system.rivers[0].operation.flow_change_cost = 7.;
        let s = solve(&c);
        let problem = SchedulingProblem::new(&c).unwrap();
        let parts = problem.objective_components(&s).unwrap();
        assert!(s.river_release[0].iter().all(|q| (q - 5.).abs() < 1e-6));
        assert!((parts.river_usage_cost - 30.).abs() < 1e-5);
        assert!(parts.river_change_cost.abs() < 1e-5);
        assert!((parts.total() - s.objective).abs() < 1e-6);
        // Lost water value 0.001 · 36000 m³ plus the usage charge.
        assert!((s.objective + 36. + 30.).abs() < 1e-4);
    }
}

#[test]
fn the_cheaper_route_carries_the_required_release() {
    let a = solve(&routes(vec![0., 1.], 1., 2.));
    assert!((a.river_release[0][0] - 5.).abs() < 1e-6 && a.river_release[1][0].abs() < 1e-6);
    let b = solve(&routes(vec![0., 1.], 2., 1.));
    assert!(b.river_release[0][0].abs() < 1e-6 && (b.river_release[1][0] - 5.).abs() < 1e-6);
    let mut c = routes(vec![0., 1.], 1., 2.);
    c.system.rivers[0].operation.flow_cost = -1.;
    assert!(SchedulingProblem::new(&c).is_err());
}

/// A closed tunnel between two lakes with a 6 m³/s floor on its observed flow.
fn closed_tunnel(allowance: f64) -> ScheduleCase {
    let mut link = Tunnel::new("Link", "Upper", "Lower", 10., 5.);
    link.opening = 0.;
    let mut gauge = FlowRequirement::new("Tunnel flow");
    gauge.tunnels = vec!["Link".into()];
    ScheduleCase {
        terminal_values: vec![],
        soft_constraints: vec![SoftConstraint {
            name: "Tunnel minimum".into(),
            target: SoftTarget::ObservedFlow {
                requirement: "Tunnel flow".into(),
                start_time: 0.,
                end_time: 2.,
            },
            lower: Some(PenaltyLimit {
                value: 6.,
                allowance,
                cost: 0.001,
            }),
            upper: None,
        }],
        reserve_groups: vec![],
        flow_requirements: vec![gauge],
        transport_substeps: 1,
        operations: vec![OperationalSeries {
            object: Object::Tunnel("Link".into()),
            attribute: Attribute::Opening,
            times: vec![0.],
            values: vec![0.],
        }],
        system: HydroSystem {
            reservoirs: vec![lake("Upper", 100., 5e5, 0.), lake("Lower", 20., 1e5, 0.)],
            tunnels: vec![link],
            ..Default::default()
        },
        grid: vec![0., 1., 2.],
        prices: vec![0.; 2],
        inflows: BTreeMap::new(),
        commitment: BTreeMap::new(),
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
    assert_eq!(s.soft_slacks.len(), 1);
    assert!((s.soft_slacks[0].lower - 6.).abs() < 1e-6);
    assert!((s.soft_penalty_cost - 43.2).abs() < 1e-6);
    assert!((s.objective + 43.2).abs() < 1e-6);
    let parts = SchedulingProblem::new(&c)
        .unwrap()
        .objective_components(&s)
        .unwrap();
    assert!((parts.soft_penalty_cost - 43.2).abs() < 1e-6);
    // The components recompute the observed flow instead of trusting the report.
    let mut reported = s.clone();
    reported.observed_flow = vec![vec![6.; 2]];
    let parts = SchedulingProblem::new(&c)
        .unwrap()
        .objective_components(&reported)
        .unwrap();
    assert!((parts.soft_penalty_cost - 43.2).abs() < 1e-6);
    assert!(parts.release_penalty_cost.abs() < 1e-12 && parts.river_usage_cost.abs() < 1e-12);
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
    c.operations.clear();
    c.system.tunnels[0].gate_positions = vec![0., 1.];
    c.soft_constraints[0].lower = Some(PenaltyLimit {
        value: 3.,
        allowance: 3.,
        cost: 0.001,
    });
    let s = solve(&c);
    // Full opening passes 4 m³/s, above the 3 m³/s floor: no penalty.
    assert!(s.tunnel_flow[0].iter().all(|q| (q - 4.).abs() < 1e-6));
    assert!(s.soft_penalty_cost.abs() < 1e-9);
}
