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
/// The opening in the hour before the start.
fn stood_at(opening: f64) -> History {
    History::steps(vec![-1., 0.], vec![opening])
}
fn gate(c: &mut ScheduleCase) -> &mut Gate {
    c.system.tunnels[0].gate.as_mut().unwrap()
}
fn case() -> ScheduleCase {
    let mut e = Tunnel::new("Link", "Upper", "Lower", 10., Element::loss_gate(5.));
    e.gate = Some(Gate {
        history: stood_at(0.),
        adjustment_cost: 10.,
        ..Gate::positions([0., 0.25, 1.])
    });
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake("Upper", 100., 5e5, 0.), lake("Lower", 20., 1e5, 0.01)],
            tunnels: vec![e],
            ..Default::default()
        },
        vec![0., 1., 2.],
        vec![0.; 2],
    )
}
/// Prescribed positions of the adjustable gate.
fn positions(times: Vec<f64>, values: Vec<f64>) -> Limit {
    Limit::new("Position", Quantity::opening("Link")).equal(Series::steps(times, values))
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
    gate(&mut c).adjustment_cost = 1000.;
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![0., 0.]);
    assert!(s.objective.abs() < 1e-4);
}
#[test]
fn opening_schedule_is_hard_after_its_first_knot_and_free_before_it() {
    let mut c = case();
    c.grid = vec![0., 1., 2., 3.];
    c.prices = Series::on_grid(&c.grid, vec![0.; 3]);
    c.limits.push(positions(vec![1., 2.], vec![1., 0.]));
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![1., 1., 0.]);
    assert!((s.gate_adjustment_cost - 20.).abs() < 1e-8);
}
#[test]
fn prescribed_positions_charge_initial_and_later_absolute_changes() {
    let mut c = case();
    c.limits.push(positions(vec![0., 1.], vec![1., 0.25]));
    // The gate need not have stood at a position that it can still take.
    gate(&mut c).history = stood_at(0.5);
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![1., 0.25]);
    assert!((s.gate_adjustment_cost - 12.5).abs() < 1e-8);
    assert!((s.tunnel_flow[0][0] - 4.).abs() < 1e-6);
    assert!((s.tunnel_flow[0][1] - 2.).abs() < 1e-6);
    assert!((s.objective - 203.5).abs() < 1e-4);
    // The first movement is free if the opening before the start is unknown.
    gate(&mut c).history = History::default();
    let s = solve(&c);
    assert!((s.gate_adjustment_cost - 7.5).abs() < 1e-8);
    assert!((s.objective - 208.5).abs() < 1e-4);
}
#[test]
fn gate_resistance_curves_remain_physical_during_position_optimization() {
    let mut c = case();
    let e = &mut c.system.tunnels[0];
    e.gate.as_mut().unwrap().openings = Gate::positions([0., 0.5, 1.]).openings;
    let losses = Element::gate_with_loss(vec![0.5, 1.], vec![5., 1e-9]).unwrap();
    e.passage = Passage::new(vec![Element::loss(5.), losses]);
    let s = solve(&c);
    assert_eq!(s.tunnel_opening[0], vec![1., 1.]);
    assert!((s.objective - 278.).abs() < 1e-4);
}
#[test]
fn unlisted_openings_and_malformed_gates_are_rejected() {
    let mut c = case();
    c.limits.push(positions(vec![1.], vec![0.5]));
    assert!(SchedulingProblem::new(&c).is_err());
    crate::set_limits(&mut c, vec![]);
    let rejected = |gate: Option<Gate>, limits: Vec<Limit>| {
        let mut c = case();
        c.system.tunnels[0].gate = gate;
        c.limits = limits;
        SchedulingProblem::new(&c).is_err()
    };
    let between = || vec![Limit::new("Half", Quantity::opening("Link")).equal(0.5)];
    assert!(!rejected(Some(Gate::between(0.2, 1.)), between()));
    assert!(rejected(None, between()));
    assert!(rejected(Some(Gate::positions([])), vec![]));
    assert!(rejected(Some(Gate::positions([1., 0.])), vec![]));
    assert!(rejected(Some(Gate::fixed(1.5)), vec![]));
    let mut gate = Gate::fixed(1.);
    gate.history = stood_at(1.5);
    assert!(rejected(Some(gate), vec![]));
}

/// A gate that is shut, or stands at 0.1, or anywhere from 0.3 to 0.6.
#[test]
fn a_gate_can_combine_positions_and_ranges() {
    // 80 m = (5 / b) Q², so 1 m³/s needs b = 1/16, 1.2649 needs 0.1 and
    // 2.5 m³/s needs 0.390625. The flow has to lie within a hundredth of it.
    for (flow, opening) in [(0., 0.), (1.26491, 0.1), (2.5, 0.390625)] {
        let mut c = continuous(None, vec![0.; 2]);
        gate(&mut c).openings = vec![
            Opening::At(0.),
            Opening::At(0.1),
            Opening::Between(Bounds::new(0.3, 0.6)),
        ];
        c.limits = vec![
            Limit::new("Flow", Quantity::flow("Link"))
                .min(flow - 1e-3)
                .max(flow + 1e-3),
        ];
        let s = solve_and_replay(&c);
        for b in &s.tunnel_opening[0] {
            assert!((b - opening).abs() < 1e-3, "{flow}: {b}");
        }
        let result = SchedulingProblem::new(&c)
            .unwrap()
            .solve_with_gap(&SolveOptions::default(), 1e-3)
            .unwrap();
        assert!(result.bound.upper_bound >= s.objective - 1e-6);
    }
    // 1 m³/s lies between the positions.
    let mut c = continuous(None, vec![1.; 2]);
    gate(&mut c).openings = vec![Opening::At(0.1), Opening::Between(Bounds::new(0.3, 0.6))];
    let refused = SchedulingProblem::new(&c).unwrap().solve(&SolveOptions {
        time_limit: 3.,
        ..Default::default()
    });
    assert!(refused.map_or(true, |s| !s.validation.feasible));
}

#[test]
fn a_small_opening_retains_pressure_accuracy_while_storage_changes() {
    let mut c = case();
    c.grid = vec![0., 1.];
    c.prices = Series::on_grid(&c.grid, vec![0.]);
    c.system.tunnels[0].gate = Some(Gate::fixed(1e-8));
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
    link.gate = Some(Gate::positions([0., 1.]));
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
/// that may also close exactly. Its flow is prescribed.
fn continuous(gate: Option<Element>, flow: Vec<f64>) -> ScheduleCase {
    let mut c = case();
    let e = &mut c.system.tunnels[0];
    e.gate = Some(Gate {
        history: stood_at(0.),
        ..Gate::between(0.2, 1.).or_shut()
    });
    if let Some(gate) = gate {
        e.passage = Passage::new(vec![Element::loss(1.), gate]);
    }
    c.system.reservoirs[1].water_value = 0.;
    c.system.reservoirs[0].water_value = 0.01;
    c.limits =
        vec![Limit::new("Flow", Quantity::flow("Link")).equal(Series::steps(vec![0., 1.], flow))];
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
    gate(&mut c).adjustment_cost = 10.;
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
    c.system.tunnels[0].gate = Some(Gate::between(0., 1.));
    assert!(SchedulingProblem::new(&c).is_err());
    let mut c = continuous(None, vec![3., 3.]);
    gate(&mut c).openings.push(Opening::At(0.5));
    assert!(SchedulingProblem::new(&c).is_err());
    // An open initial position in the range is admitted, and a restart that
    // leaves the gate at an interior opening gives a valid case.
    let mut c = continuous(None, vec![3., 3.]);
    gate(&mut c).history = stood_at(0.5);
    let s = solve(&c);
    let next = SchedulingProblem::new(&c)
        .unwrap()
        .restart_case(&s, 1.)
        .unwrap();
    assert!(
        (next.system.tunnels[0]
            .gate
            .as_ref()
            .unwrap()
            .history
            .last()
            .unwrap()
            - 0.5625)
            .abs()
            < 1e-6
    );
    assert!(SchedulingProblem::new(&next).is_ok());
    // A prescribed opening in the range is held, also in the continuous mode.
    let mut c = continuous(None, vec![0., 100.]);
    c.limits = vec![positions(vec![0.], vec![0.25])];
    let s = solve(&c);
    assert!(s.tunnel_opening[0].iter().all(|b| *b == 0.25));
    assert!(s.tunnel_flow[0].iter().all(|q| (q - 2.).abs() < 1e-6));
}

#[test]
fn an_adjustable_gate_that_could_exceed_the_capacity_passes_as_much_as_it_may() {
    // Fully open, each gate would pass more than the 15 m³/s that the tunnel may
    // carry. The upper lake falls, so the gate has to open further each hour.
    let sluice = || Element::gate(90., Section::rectangle(4., 3.).unwrap());
    let crest = Element::opening(92., Section::channel(4.).unwrap());
    let between = |least: f64| Gate::between(least, 1.);
    let or_shut: Gate =
        serde_json::from_str(r#"{"openings": [0, {"min": 0.2, "max": 1}]}"#).unwrap();
    let cases = [
        (vec![Element::loss_gate(0.3)], between(0.2), "Lower"),
        (vec![Element::loss_gate(0.3)], or_shut, "Lower"),
        (vec![crest, Element::loss_gate(0.3)], between(0.2), "Lower"),
        (vec![sluice()], between(0.05), "Lower"),
        (vec![sluice()], between(0.), "Brook"),
    ];
    for (elements, gate, target) in cases {
        let lake = |name: &str, bottom: f64, value: f64| Reservoir {
            storage: Bounds::new(0., 6e6),
            level: StorageCurve::Polynomial {
                reference_volume: 0.,
                elevation: bottom,
                slope: 1e-5 / 3.,
                curvature: 0.,
            },
            ..lake(name, bottom, 3e6, value)
        };
        let mut tunnel = Tunnel::new("Link", "Upper", target, 15., Passage::new(elements));
        tunnel.gate = Some(gate);
        let brook = River {
            minimum_flow: 0.,
            switching: Default::default(),
            name: "Brook".into(),
            source: "Below".into(),
            target: "Lower".into(),
            capacity: 200.,
            transport: RiverTransport::Fixed { delay: 0. },
            allocation: 1.,
            inflow: 0.0.into(),
            water_value: 0.,
            history: Default::default(),
        };
        let c = ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![lake("Upper", 90., 0.), lake("Lower", 5., 0.01)],
                tunnels: vec![tunnel],
                rivers: if target == "Brook" {
                    vec![brook]
                } else {
                    vec![]
                },
                ..Default::default()
            },
            (0..=4).map(f64::from).collect(),
            vec![0.; 4],
        );
        let s = solve(&c);
        for &q in &s.tunnel_flow[0] {
            assert!(q > 14.9 && q <= 15.000_01, "{:?}", s.tunnel_flow);
        }
    }
}
