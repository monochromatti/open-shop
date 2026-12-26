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
fn case() -> ScheduleCase {
    let mut e = Tunnel::new("Link", "Upper", "Lower", 10., 5.);
    e.opening = 0.;
    e.gate_positions = vec![0., 0.25, 1.];
    e.gate_adjustment_cost = 10.;
    ScheduleCase {
        terminal_values: vec![],
        soft_constraints: vec![],
        reserve_groups: vec![],
        flow_requirements: vec![],
        transport_substeps: 1,
        operations: vec![],
        system: HydroSystem {
            reservoirs: vec![lake("Upper", 100., 5e5, 0.), lake("Lower", 20., 1e5, 0.01)],
            tunnels: vec![e],
            ..Default::default()
        },
        grid: vec![0., 1., 2.],
        prices: vec![0.; 2],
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
fn discrete_gates_are_optimized_even_when_no_unit_commitments_are_free() {
    let c = case();
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![1., 1.]);
    assert!(s.tunnel_flow[0].iter().all(|q| (*q - 4.).abs() < 1e-6));
    assert!((s.gate_adjustment_cost - 10.).abs() < 1e-8);
    assert!((s.objective - 278.).abs() < 1e-4);
}
#[test]
fn adjustment_cost_can_make_remaining_closed_optimal() {
    let mut c = case();
    c.system.tunnels[0].gate_adjustment_cost = 1000.;
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![0., 0.]);
    assert!(s.objective.abs() < 1e-4);
}
#[test]
fn opening_schedule_is_hard_after_its_first_knot_and_free_before_it() {
    let mut c = case();
    c.grid = vec![0., 1., 2., 3.];
    c.prices = vec![0.; 3];
    c.operations.push(OperationalSeries {
        object: Object::Tunnel("Link".into()),
        attribute: Attribute::Opening,
        times: vec![1., 2.],
        values: vec![1., 0.],
    });
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![1., 1., 0.]);
    assert!((s.gate_adjustment_cost - 20.).abs() < 1e-8);
}
#[test]
fn prescribed_positions_charge_initial_and_later_absolute_changes() {
    let mut c = case();
    let e = &mut c.system.tunnels[0];
    e.gate_positions.clear();
    e.opening = 0.5;
    e.gate_adjustment_cost = 10.;
    c.operations.push(OperationalSeries {
        object: Object::Tunnel("Link".into()),
        attribute: Attribute::Opening,
        times: vec![0., 1.],
        values: vec![1., 0.25],
    });
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![1., 0.25]);
    assert!((s.gate_adjustment_cost - 12.5).abs() < 1e-8);
    assert!((s.tunnel_flow[0][0] - 4.).abs() < 1e-6);
    assert!((s.tunnel_flow[0][1] - 2.).abs() < 1e-6);
    assert!((s.objective - 203.5).abs() < 1e-4);
}
#[test]
fn gate_resistance_curves_remain_physical_during_position_optimization() {
    let mut c = case();
    let e = &mut c.system.tunnels[0];
    e.gate_positions = vec![0., 0.5, 1.];
    let losses = Element::gate_with_loss(vec![0.5, 1.], vec![5., 1e-9]).unwrap();
    e.passage = Some(Passage::new(vec![Element::Loss { factor: 5. }, losses]));
    e.loss_factor = 0.;
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![1., 1.]);
    assert!((s.objective - 278.).abs() < 1e-4);
}
#[test]
fn undeclared_schedules_and_invalid_initial_gate_positions_are_rejected() {
    let mut c = case();
    c.operations.push(OperationalSeries {
        object: Object::Tunnel("Link".into()),
        attribute: Attribute::Opening,
        times: vec![10.],
        values: vec![0.5],
    });
    assert!(SchedulingProblem::new(&c).is_err());
    c.operations.clear();
    c.system.tunnels[0].initial_opening = Some(0.5);
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn a_small_opening_retains_pressure_accuracy_while_storage_changes() {
    let mut c = case();
    c.grid = vec![0., 1.];
    c.prices = vec![0.];
    let e = &mut c.system.tunnels[0];
    e.gate_positions.clear();
    e.opening = 1e-8;
    e.gate_adjustment_cost = 0.;
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 5e5,
        elevation: 100.,
        slope: 1e-4,
        curvature: 0.,
    };
    let s = solve(&c);
    let expected = 160. / (0.18 + (0.18_f64.powi(2) + 4. * 5e8 * 80.).sqrt());
    assert!((s.tunnel_flow[0][0] - expected).abs() < 1e-11);
    assert!(s.validation.pressure_balance < 1e-6);
}

#[test]
fn closed_gate_does_not_transmit_a_head_bound() {
    let mut c = case();
    // The 80 m difference is impossible across the open link at this
    // capacity. The closed position still admits the two reservoir heads.
    let link = &mut c.system.tunnels[0];
    link.capacity = 1.;
    link.gate_positions = vec![0., 1.];
    let mut problem = SchedulingProblem::new(&c).unwrap();
    let result = problem
        .solve_with_gap(
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
            1e-5,
        )
        .unwrap();
    assert_eq!(result.schedule.tunnel_opening[0], [0., 0.]);
    assert!(result.schedule.objective.abs() < 1e-6);
    assert!(result.bound.upper_bound.abs() < 1e-5);
}

/// Upper (100 m) and Lower (20 m) joined by a continuous gate on [0.2, 1]
/// that may also close exactly. Its observed flow is fixed by a requirement.
fn continuous(gate: Option<Element>, flow: Vec<f64>) -> ScheduleCase {
    let mut c = case();
    let e = &mut c.system.tunnels[0];
    e.gate_positions = vec![0.];
    e.continuous_opening = Some(Bounds::new(0.2, 1.));
    e.gate_adjustment_cost = 0.;
    if let Some(gate) = gate {
        e.loss_factor = 0.;
        e.passage = Some(Passage::new(vec![Element::Loss { factor: 1. }, gate]));
    }
    c.system.reservoirs[1].water_value = 0.;
    c.system.reservoirs[0].water_value = 0.01;
    let mut gauge = FlowRequirement::new("Gauge");
    gauge.tunnels = vec!["Link".into()];
    c.flow_requirements = vec![gauge];
    for attribute in [Attribute::FlowMin, Attribute::FlowMax] {
        c.operations.push(OperationalSeries {
            object: Object::FlowRequirement("Gauge".into()),
            attribute,
            times: vec![0., 1.],
            values: flow.clone(),
        });
    }
    c
}

fn solve_and_replay(c: &ScheduleCase) -> Schedule {
    let s = solve(c);
    let (fine, error) = SchedulingProblem::new(c)
        .unwrap()
        .validate_replay(&s, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
    s
}

#[test]
fn a_continuous_gate_finds_an_interior_opening_for_a_required_flow() {
    // 80 m = (5 / b) Q², so Q = 4 √b: 3 m³/s needs b = 9/16. The ends of
    // the range give 1.79 and 4 m³/s.
    let s = solve_and_replay(&continuous(None, vec![3., 3.]));
    for t in 0..2 {
        assert!(
            (s.tunnel_opening[0][t] - 0.5625).abs() < 1e-6,
            "{:?}",
            s.tunnel_opening
        );
        assert!((s.tunnel_flow[0][t] - 3.).abs() < 1e-6);
    }
    // The coupled bound with b and r = 5 / b encloses the schedule.
    let bounded = SchedulingProblem::new(&continuous(None, vec![3., 3.]))
        .unwrap()
        .solve_with_gap(
            &SolveOptions {
                time_limit: 10.,
                ..Default::default()
            },
            1e-4,
        )
        .unwrap();
    assert!(bounded.bound.upper_bound >= s.objective - 1e-6);
    assert!(bounded.bound.upper_bound - s.objective < 1e-3 * s.objective.abs().max(1.));
    // The gate takes R(b) = 80 / 9 − 1, and 1 / √R is linear in b between
    // the data 10 at b = 0.5 and 1 at b = 1.
    let gate = Element::gate_with_loss(vec![0.2, 0.5, 1.], vec![100., 10., 1.]).unwrap();
    let s = solve_and_replay(&continuous(Some(gate), vec![3., 3.]));
    let narrow = 0.1f64.sqrt();
    let b = 0.5 + 0.5 * ((80f64 / 9. - 1.).sqrt().recip() - narrow) / (1. - narrow);
    for t in 0..2 {
        assert!(
            (s.tunnel_opening[0][t] - b).abs() < 1e-6,
            "{:?}",
            s.tunnel_opening
        );
    }
}

#[test]
fn a_closed_continuous_gate_stops_flow_and_can_reopen_at_an_interior_position() {
    // No flow is wanted first: only exact closure gives it, since the open
    // range passes at least 1.79 m³/s. Then 3 m³/s reopens the gate.
    let mut c = continuous(None, vec![0., 3.]);
    c.system.tunnels[0].gate_adjustment_cost = 10.;
    let s = solve_and_replay(&c);
    assert_eq!(s.tunnel_opening[0][0], 0.);
    assert_eq!(s.tunnel_flow[0][0], 0.);
    assert!((s.tunnel_opening[0][1] - 0.5625).abs() < 1e-6);
    // The initial opening is 0: one change of 0.5625 at 10 per unit position.
    assert!((s.gate_adjustment_cost - 5.625).abs() < 1e-5);
    // A closed gate under 80 m of head difference stays dry in reconstruction.
    let mut controls = s.controls().unwrap();
    controls.tunnel_opening[0] = vec![0., 0.];
    let r = SchedulingProblem::new(&c)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(r.tunnel_flow[0].iter().all(|q| *q == 0.));
    // An opening outside every admitted state is rejected.
    controls.tunnel_opening[0] = vec![0.1, 0.5];
    assert!(
        SchedulingProblem::new(&c)
            .unwrap()
            .reconstruct(&controls)
            .is_err()
    );
}

#[test]
fn continuous_gate_inputs_are_validated() {
    let mut c = continuous(None, vec![3., 3.]);
    c.system.tunnels[0].continuous_opening = Some(Bounds::new(0., 1.));
    assert!(SchedulingProblem::new(&c).is_err());
    let mut c = continuous(None, vec![3., 3.]);
    c.system.tunnels[0].gate_positions = vec![0., 0.5];
    assert!(SchedulingProblem::new(&c).is_err());
    // An open initial position in the range is admitted, and a restart that
    // leaves the gate at an interior opening gives a valid case.
    let mut c = continuous(None, vec![3., 3.]);
    c.system.tunnels[0].initial_opening = Some(0.5);
    let s = solve(&c);
    let next = SchedulingProblem::new(&c)
        .unwrap()
        .restart_case(&s, 1.)
        .unwrap();
    assert!((next.system.tunnels[0].initial_opening.unwrap() - 0.5625).abs() < 1e-6);
    assert!(SchedulingProblem::new(&next).is_ok());
    c.system.tunnels[0].initial_opening = Some(0.1);
    assert!(SchedulingProblem::new(&c).is_err());
    // A prescribed opening in the range is held, also in the continuous mode.
    let mut c = continuous(None, vec![0., 100.]);
    c.operations.retain(|o| o.attribute != Attribute::FlowMax);
    c.operations[0].values = vec![0., 0.];
    c.operations.push(OperationalSeries {
        object: Object::Tunnel("Link".into()),
        attribute: Attribute::Opening,
        times: vec![0.],
        values: vec![0.25],
    });
    let s = solve(&c);
    assert!(s.tunnel_opening[0].iter().all(|b| *b == 0.25));
    assert!(s.tunnel_flow[0].iter().all(|q| (q - 2.).abs() < 1e-6));
}
