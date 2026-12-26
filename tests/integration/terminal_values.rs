use openshop::*;
use serde_json::json;

fn lake() -> ScheduleCase {
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![Reservoir {
                inflow: Default::default(),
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
                history: Default::default(),
            }],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.0.into(),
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
    )
}

fn controls(flow: f64) -> Controls {
    Controls {
        reserve_capacity: None,
        head_guess: None,
        commitment: vec![vec![true]],
        unit_flow: vec![vec![flow]],
        river_withdrawal: vec![],
        river_opening: vec![],
        tunnel_opening: vec![],
    }
}

#[test]
fn dispatch_and_bound_agree_at_terminal_cut_switch() {
    let mut case = lake();
    case.system.reservoirs[0].water_value = 1.; // Replaced by group, not added.
    case.terminal_values = serde_json::from_value(json!([{"name":"valley","slices":[{"cuts":[
        {"rhs":10000.,"storage":{"Lake":{"reference_mm3":0.482,"value_per_mm3":40000.}}},
        {"rhs":10000.,"storage":{"Lake":{"reference_mm3":0.482,"value_per_mm3":10000.}}}
    ]}]}]))
    .unwrap();
    // Revenue is 0.024525 per m³. Release exactly 18,000 m³ down to
    // the kink where the opportunity cost rises from 0.01 to 0.04.
    let expected = 5. * 100. * 0.00981 * 100. * 0.9 - 180.;
    for shift in [0., 1e12] {
        for cut in &mut case.terminal_values[0].slices[0].cuts {
            cut.rhs = 10000. + shift;
        }
        let mut problem = SchedulingProblem::new(&case).unwrap();
        for (q, index) in [(4., 1), (6., 0)] {
            let s = problem.reconstruct(&controls(q)).unwrap();
            let components = problem.objective_components(&s).unwrap();
            let report = &components.terminal_income[0];
            assert_eq!(report.binding[0].index, index);
            assert!((components.total() - s.objective).abs() < 1e-7);
            assert!(
                (report.end_value - shift - (if index == 1 { 10036. } else { 9856. })).abs() < 1e-3
            );
        }
        let result = problem
            .solve_with_gap(&SolveOptions::default(), 3e-5) // 0.008 of `expected`
            .unwrap();
        assert!(
            (result.schedule.objective - expected).abs() < 0.01,
            "{:?}",
            result.bound
        );
        assert!((result.bound.upper_bound - expected).abs() < 0.01);
        assert!((result.schedule.unit_flow[0][0] - 5.).abs() < 1e-4);
        let schedule = problem.solve(&SolveOptions::default()).unwrap();
        assert!(
            (schedule.objective - expected).abs() < 0.02,
            "{}",
            schedule.objective
        );
    }
}

#[test]
fn interpolate_independent_envelopes_with_last_week_inflows() {
    let mut case = lake();
    case.grid = vec![0., 20., 104., 188.];
    case.prices = Series::on_grid(&case.grid, vec![901., 25., 75.]);
    let mut lower = case.system.reservoirs[0].clone();
    lower.name = "Lower".into();
    case.system.reservoirs.push(lower);
    crate::set_inflow(&mut case, "Lake", vec![0., 0.5, 0.5]);
    case.terminal_values=serde_json::from_value(json!([{"name":"joint","slices":[
        {"price":40.,"cuts":[
            {"rhs":9000.,"storage":{"Lake":{"value_per_mm3":0.},"Lower":{"value_per_mm3":0.}}},
            {"rhs":100.,"storage":{"Lake":{"value_per_mm3":1000.},"Lower":{"value_per_mm3":100.}},"inflow_per_mm3":{"Lake":1000.}}
        ]},
        {"price":80.,"cuts":[{"rhs":400.,"storage":{"Lake":{"value_per_mm3":2000.},"Lower":{"value_per_mm3":400.}}}]}
    ]}])).unwrap();
    let problem = SchedulingProblem::new(&case).unwrap();
    let mut idle = controls(0.);
    idle.commitment = vec![vec![false; 3]];
    idle.unit_flow = vec![vec![0.; 3]];
    let schedule = problem.reconstruct(&idle).unwrap();
    let components = problem.objective_components(&schedule).unwrap();
    let report = &components.terminal_income[0];
    assert_eq!(
        report
            .binding
            .iter()
            .map(|b| (b.weight, b.index))
            .collect::<Vec<_>>(),
        [(0.75, 1), (0.25, 0)]
    );
    let expected = 0.75 * (100. + 802.4 + 50. + 302.4) + 0.25 * (400. + 1604.8 + 200.);
    assert!((report.end_value - expected).abs() < 1e-7);
    assert!((schedule.objective - 302.4 * 1.25).abs() < 1e-7);
}

#[test]
fn reject_overlapping_groups_and_invalid_unused_slices() {
    let mut case = lake();
    let group:TerminalValueGroup=serde_json::from_value(json!({"name":"A","slices":[{"price":0.,"cuts":[{"rhs":1.,"storage":{"Lake":{"value_per_mm3":1.}}}]}]})).unwrap();
    case.terminal_values = vec![group.clone(), group.clone()];
    case.terminal_values[1].name = "B".into();
    assert!(SchedulingProblem::new(&case).is_err());
    case.terminal_values.pop();
    let mut extra = group.slices[0].clone();
    extra.price = Some(1.);
    case.terminal_values[0].slices.push(extra);
    case.terminal_values[0].slices[0].cuts[0].storage.clear();
    assert!(SchedulingProblem::new(&case).is_err());
}

#[test]
fn a_delayed_release_uses_the_initial_cut_and_short_week_scaling() {
    let mut case = lake();
    let mut upper = case.system.reservoirs[0].clone();
    upper.name = "Upper".into();
    case.system.reservoirs.push(upper);
    case.system.rivers.push(
        serde_json::from_value(json!({
            "name":"reach","source":"Upper","target":"Lake","capacity":5.,
            "transport":{"kind":"fixed","delay":1.}
        }))
        .unwrap(),
    );
    crate::set_inflow(&mut case, "Lake", vec![1.]);
    case.terminal_values=serde_json::from_value(json!([{"name":"valley","transit_to":{"reach":"Lake"},"slices":[{"cuts":[
      {"rhs":0.,"storage":{"Lake":{"reference_mm3":0.501,"value_per_mm3":20000.}},"inflow_per_mm3":{"Lake":1000.}},
      {"rhs":0.,"storage":{"Lake":{"reference_mm3":0.501,"value_per_mm3":5000.}},"inflow_per_mm3":{"Lake":1000.}}
    ]}]}])).unwrap();
    let mut c = controls(0.);
    c.commitment[0][0] = false;
    c.river_withdrawal = vec![vec![5.]];
    c.river_opening = vec![vec![1.]];
    let problem = SchedulingProblem::new(&case).unwrap();
    let schedule = problem.reconstruct(&c).unwrap();
    let parts = problem.objective_components(&schedule).unwrap();
    // Natural inflow moves the lake past the cut intersection. Water still
    // travelling receives the original slope, independent of the final cut.
    assert_eq!(schedule.terminal_income[0].binding[0].index, 1);
    assert!((schedule.terminal_income[0].end_value - 617.8).abs() < 1e-7);
    assert!((parts.transit_value - 360.).abs() < 1e-7);
    assert!((parts.reservoir_value - 33.).abs() < 1e-7);
}

#[test]
fn a_single_cut_matches_scalar_valuation_at_both_price_extremes() {
    let mut case = lake();
    case.system.reservoirs[0].water_value = 0.01;
    let reference = SchedulingProblem::new(&case)
        .unwrap()
        .reconstruct(&controls(7.))
        .unwrap();
    case.terminal_values = serde_json::from_value(json!([{"name":"lake","slices":[
        {"price":10.,"cuts":[{"rhs":-50.,"storage":{"Lake":{"value_per_mm3":10000.}}}]},
        {"price":80.,"cuts":[{"rhs":900.,"storage":{"Lake":{"value_per_mm3":10000.}}}]}
    ]}]))
    .unwrap();
    for price in [0_f64, 10., 80., 100.] {
        case.prices = price.into();
        let s = SchedulingProblem::new(&case)
            .unwrap()
            .reconstruct(&controls(7.))
            .unwrap();
        assert_eq!(s.terminal_income[0].binding.len(), 1);
        assert_eq!(
            s.terminal_income[0].binding[0].price,
            Some(price.clamp(10., 80.))
        );
        assert!(
            (s.objective - reference.objective - (price - 100.) * reference.unit_power[0][0]).abs()
                < 1e-7
        );
    }
}

#[test]
fn neighboring_prices_can_bind_at_different_storage_breakpoints() {
    let mut case = lake();
    // The price of 100 gives equal weights. Between 0.478 and 0.482 Mm³
    // the mean slope is 0.025 per m³, just above generation revenue.
    case.terminal_values = serde_json::from_value(json!([{"name":"pair","slices":[
        {"price":80.,"cuts":[
            {"rhs":0.,"storage":{"Lake":{"value_per_mm3":40000.,"reference_mm3":0.478}}},
            {"rhs":0.,"storage":{"Lake":{"value_per_mm3":10000.,"reference_mm3":0.478}}}
        ]},
        {"price":120.,"cuts":[
            {"rhs":0.,"storage":{"Lake":{"value_per_mm3":10000.,"reference_mm3":0.482}}},
            {"rhs":0.,"storage":{"Lake":{"value_per_mm3":40000.,"reference_mm3":0.482}}}
        ]}
    ]}]))
    .unwrap();
    let mut problem = SchedulingProblem::new(&case).unwrap();
    let result = problem
        .solve_with_gap(&SolveOptions::default(), 1e-4)
        .unwrap();
    assert!((result.schedule.unit_flow[0][0] - 5.).abs() < 1e-4);
    assert_eq!(result.schedule.terminal_income[0].binding.len(), 2);
    let result = problem.solve(&SolveOptions::default()).unwrap();
    assert!((result.objective - 261.45).abs() < 0.02);
}
