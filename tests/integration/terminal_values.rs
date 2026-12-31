use crate::support::*;
use serde_json::json;
use straum::*;

fn case() -> ScheduleCase {
    ScheduleCase::new(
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
    )
}

fn controls(flow: f64) -> Controls {
    Controls {
        commitment: vec![vec![true]],
        unit_flow: vec![vec![flow]],
        ..Default::default()
    }
}

#[test]
fn dispatch_and_bound_agree_at_terminal_cut_switch() {
    let mut case = case();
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
        let problem = Problem::new(&case).unwrap();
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
        let report = problem
            .solve(&with_gap(3e-5)) // 0.008 of `expected`
            .unwrap();
        let schedule = report.schedule;
        let bound = report.bound.expect("a finite bound");
        assert!((schedule.objective - expected).abs() < 0.01, "{bound:?}");
        assert!((bound.upper_bound - expected).abs() < 0.01);
        assert!((schedule.unit_flow[0][0] - 5.).abs() < 1e-4);
        let schedule = problem.solve(&SolveOptions::default()).unwrap().schedule;
        assert!(
            (schedule.objective - expected).abs() < 0.02,
            "{}",
            schedule.objective
        );
    }
}

#[test]
fn interpolate_independent_envelopes_with_last_week_inflows() {
    let mut case = case();
    case.grid = vec![0., 20., 104., 188.];
    case.prices = Series::on_grid(&case.grid, vec![901., 25., 75.]);
    let mut lower = case.system.reservoirs[0].clone();
    lower.name = "Lower".into();
    case.system.reservoirs.push(lower);
    set_inflow(&mut case, "Lake", vec![0., 0.5, 0.5]);
    case.terminal_values=serde_json::from_value(json!([{"name":"joint","slices":[
        {"price":40.,"cuts":[
            {"rhs":9000.,"storage":{"Lake":{"value_per_mm3":0.},"Lower":{"value_per_mm3":0.}}},
            {"rhs":100.,"storage":{"Lake":{"value_per_mm3":1000.},"Lower":{"value_per_mm3":100.}},"inflow_per_mm3":{"Lake":1000.}}
        ]},
        {"price":80.,"cuts":[{"rhs":400.,"storage":{"Lake":{"value_per_mm3":2000.},"Lower":{"value_per_mm3":400.}}}]}
    ]}])).unwrap();
    let problem = Problem::new(&case).unwrap();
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
    let mut case = case();
    let group:TerminalValueGroup=serde_json::from_value(json!({"name":"A","slices":[{"price":0.,"cuts":[{"rhs":1.,"storage":{"Lake":{"value_per_mm3":1.}}}]}]})).unwrap();
    case.terminal_values = vec![group.clone(), group.clone()];
    case.terminal_values[1].name = "B".into();
    assert!(rejected(&case));
    case.terminal_values.pop();
    let mut extra = group.slices[0].clone();
    extra.price = Some(1.);
    case.terminal_values[0].slices.push(extra);
    case.terminal_values[0].slices[0].cuts[0].storage.clear();
    assert!(rejected(&case));
}

#[test]
fn a_delayed_release_counts_with_the_lake_that_it_will_reach() {
    let mut case = case();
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
    set_inflow(&mut case, "Lake", vec![1.]);
    case.terminal_values=serde_json::from_value(json!([{"name":"valley","transit_to":{"reach":"Lake"},"slices":[{"cuts":[
      {"rhs":0.,"storage":{"Lake":{"reference_mm3":0.501,"value_per_mm3":20000.}},"inflow_per_mm3":{"Lake":1000.}},
      {"rhs":0.,"storage":{"Lake":{"reference_mm3":0.501,"value_per_mm3":5000.}},"inflow_per_mm3":{"Lake":1000.}}
    ]}]}])).unwrap();
    let mut c = controls(0.);
    c.commitment[0][0] = false;
    c.river_withdrawal = vec![vec![5.]];
    let problem = Problem::new(&case).unwrap();
    let schedule = problem.reconstruct(&c).unwrap();
    let parts = problem.objective_components(&schedule).unwrap();
    // With 18,000 m³ on its way and 3,600 m³ of inflow, 521,600 m³ will reach the lake,
    // 20,600 beyond the intersection of the cuts.
    assert_eq!(schedule.terminal_income[0].binding[0].index, 1);
    assert!((schedule.terminal_income[0].end_value - (604.8 + 103.)).abs() < 1e-7);
    assert!((parts.reservoir_value - (20. + 103.)).abs() < 1e-7);
    assert_eq!(parts.transit_value, 0.);
    assert!((parts.remaining_water_value - 707.8).abs() < 1e-7);
}

#[test]
fn a_single_cut_matches_scalar_valuation_at_both_price_extremes() {
    let mut case = case();
    case.system.reservoirs[0].water_value = 0.01;
    let reference = reconstruct(&case, &controls(7.));
    case.terminal_values = serde_json::from_value(json!([{"name":"lake","slices":[
        {"price":10.,"cuts":[{"rhs":-50.,"storage":{"Lake":{"value_per_mm3":10000.}}}]},
        {"price":80.,"cuts":[{"rhs":900.,"storage":{"Lake":{"value_per_mm3":10000.}}}]}
    ]}]))
    .unwrap();
    for price in [0_f64, 10., 80., 100.] {
        case.prices = price.into();
        let s = reconstruct(&case, &controls(7.));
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
    let mut case = case();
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
    let problem = Problem::new(&case).unwrap();
    let result = problem.solve(&with_gap(1e-4)).unwrap().reached(1e-4);
    assert!((result.schedule.unit_flow[0][0] - 5.).abs() < 1e-4);
    assert_eq!(result.schedule.terminal_income[0].binding.len(), 2);
    let result = problem.solve(&SolveOptions::default()).unwrap().schedule;
    assert!((result.objective - 261.45).abs() < 0.02);
}

#[test]
fn one_hour_with_cuts_from_the_next_hour_earns_as_much_as_both_together() {
    // Water earns 0.0318825 per m³ in the first hour and 0.04905 in the second, which
    // can use 36,000 m³. What is left after that is worth 0.03.
    let hour = |price: f64, volume: f64| {
        let mut case = case();
        case.prices = price.into();
        case.system.reservoirs[0].initial_storage = volume;
        case.system.reservoirs[0].water_value = 0.03;
        case
    };
    let income = |case: &ScheduleCase| {
        let problem = Problem::new(case).unwrap();
        let schedule = problem
            .solve(&with_gap(1e-4))
            .unwrap()
            .reached(1e-4)
            .schedule;
        problem
            .objective_components(&schedule)
            .unwrap()
            .income_to_go()
    };
    let volumes = [0., 36_000., 1e6];
    let incomes = volumes.map(|v| income(&hour(200., v)));
    let next = cuts_from_incomes(&["Lake".into()], &volumes.map(|v| vec![v]), &incomes).unwrap();
    assert_eq!(next.cuts.len(), 2);

    let mut first = hour(130., 40_000.);
    first.terminal_values = vec![TerminalValueGroup {
        name: "next hour".into(),
        slices: vec![PriceSlice {
            price: None,
            cuts: next.cuts,
        }],
        transit_to: Default::default(),
    }];
    let mut both = hour(130., 40_000.);
    both.grid = vec![0., 1., 2.];
    both.prices = Series::on_grid(&both.grid, vec![130., 200.]);
    let expected = 4_000. * 0.0318825 + 36_000. * 0.04905;
    for found in [income(&first), income(&both)] {
        assert!((found - expected).abs() < 0.2, "{found} against {expected}");
    }
}

#[test]
fn releases_stop_where_lake_and_river_water_together_reach_the_bend() {
    let mut case = case();
    case.prices = 0_f64.into();
    let mut upper = case.system.reservoirs[0].clone();
    upper.name = "Upper".into();
    upper.water_value = 0.01;
    case.system.reservoirs.push(upper);
    case.system.rivers.push(
        serde_json::from_value(json!({
            "name":"reach","source":"Upper","target":"Lake","capacity":5.,
            "transport":{"kind":"fixed","delay":1.},
            "history":{"times":[-1.,0.],"values":[1.]}
        }))
        .unwrap(),
    );
    // Water below 509,000 m³ is worth 0.02 and above it 0.005. From the start 3,600 m³ are
    // on their way, so 5,400 m³ more gain 0.02 − 0.01 each.
    case.terminal_values = serde_json::from_value(json!([{
        "name":"valley","transit_to":{"reach":"Lake"},"slices":[{"cuts":[
            {"rhs":0.,"storage":{"Lake":{"reference_mm3":0.509,"value_per_mm3":20000.}}},
            {"rhs":0.,"storage":{"Lake":{"reference_mm3":0.509,"value_per_mm3":5000.}}}
        ]}]
    }]))
    .unwrap();
    let options = SolveOptions {
        max_absolute_gap: Some(0.01),
        ..Default::default()
    };
    let problem = Problem::new(&case).unwrap();
    let found = problem.solve(&options).unwrap();
    assert!((found.schedule.objective - 54.).abs() < 0.02);
    assert!((found.schedule.river_withdrawal[0][0] - 1.5).abs() < 1e-3);
    let gap = found.bound.unwrap().gap.unwrap();
    assert!(gap.absolute <= 0.01, "{gap:?}");
}

#[test]
fn releases_from_before_the_start_can_outlast_the_horizon() {
    // At the end, 180,000 m³ is still on its way after ten hours of 5 m³/s, although the
    // horizon is an hour. The history may also exceed the capacity.
    for (rate, slopes, expected) in [
        (5., [2e4, 1e4], 342.),
        (5., [-2e4, -1e4], 180.),
        (50., [2e4, 1e4], 342.),
    ] {
        let mut case = case();
        case.prices = 0_f64.into();
        case.system.reservoirs[0].storage = Bounds::new(0., 2e5);
        case.system.reservoirs[0].initial_storage = 0.;
        let mut upper = lake("Upper", flat(200.));
        upper.water_value = 0.001;
        case.system.reservoirs.push(upper);
        let reach = json!({"name":"reach","source":"Upper","target":"Lake","capacity":5.,
            "transport":{"kind":"fixed","delay":10.},
            "history":{"times":[-10.,0.],"values":[rate]}});
        case.system
            .rivers
            .push(serde_json::from_value(reach).unwrap());
        let cuts = slopes.map(|slope| {
            json!({"rhs":0.,"storage":{"Lake":{"reference_mm3":0.06 * rate,"value_per_mm3":slope}}})
        });
        case.terminal_values = serde_json::from_value(json!([{
            "name":"valley","transit_to":{"reach":"Lake"},"slices":[{"cuts":cuts}]
        }]))
        .unwrap();
        let problem = Problem::new(&case).unwrap();
        let options = SolveOptions {
            max_absolute_gap: Some(0.01),
            ..Default::default()
        };
        let found = problem.solve(&options).unwrap();
        let objective = found.schedule.objective;
        assert!(
            (objective - expected).abs() < 0.02,
            "{objective} {expected}"
        );
        assert!(found.bound.unwrap().gap.unwrap().absolute <= 0.01);
    }
}
