use openshop::*;
fn case() -> ScheduleCase {
    ScheduleCase {
        limits: vec![crate::held("Unit", true)],
        ..ScheduleCase::new(
            HydroSystem {
                reservoirs: vec![Reservoir {
                    inflow: Default::default(),
                    name: "Lake".into(),
                    storage: Bounds::new(0., 1e6),
                    initial_storage: 5e5,
                    level: StorageCurve::Polynomial {
                        reference_volume: 0.,
                        elevation: 100.,
                        slope: 0.,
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
                    Bounds::new(90., 110.),
                    Efficiency::constant(0.9),
                )],
                ..Default::default()
            },
            vec![0., 1., 3.],
            vec![100., 10.],
        )
    }
}
fn gauge() -> Limit {
    Limit::new("Gauge", Quantity::flow("Unit"))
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
fn rate_and_total_volume_limits_preserve_previously_counted_water() {
    let mut c = case();
    // 5000 m³ in the hour before the start, and at most 86000 m³ in all.
    let past = History::steps(vec![-1., 0.], vec![5000. / 3600.]);
    crate::set_limits(
        &mut c,
        vec![
            gauge().max(8.),
            Limit::new("Volume", Quantity::flow("Unit"))
                .between(-1., 3.)
                .max(86000. / (4. * 3600.)),
        ],
    );
    c.limits[1].history = past;
    let s = solve(&c);
    assert!((s.unit_flow[0][0] - 8.).abs() < 1e-5);
    assert!((s.unit_flow[0][1] - 7.25).abs() < 1e-5);
    assert_eq!(s.limits[0].windows, vec![[0., 1.], [1., 3.]]);
    assert!((s.limits[1].values[0] * 4. * 3600. - 86000.).abs() < 0.01);
}
#[test]
fn a_period_may_begin_and_end_within_operating_intervals() {
    let mut c = case();
    c.limits
        .push(gauge().between(0.25, 2.5).equal(40000. / 8100.));
    let s = solve(&c);
    assert!((s.unit_flow[0][0] - 34600. / 2700.).abs() < 1e-5);
    assert!((s.unit_flow[0][1] - 1.).abs() < 1e-5);
}
#[test]
fn rolling_average_ramps_check_both_sides_of_a_control_change() {
    let mut c = case();
    let mut limit = gauge()
        .measure(Measure::Change)
        .window(Window::Rolling(1.))
        .max(1.);
    limit.history = History::steps(vec![-2., -1., 0.], vec![2., 4.]);
    c.limits.push(limit);
    let s = solve(&c);
    assert!((s.unit_flow[0][0] - 5.).abs() < 1e-5);
    assert!((s.unit_flow[0][1] - 6.).abs() < 1e-5);
}
#[test]
fn changes_between_periods_use_time_weighted_historical_averages() {
    let mut c = case();
    let mut limit = gauge()
        .measure(Measure::Change)
        .window(Window::Periods(vec![-1., 0., 1., 3.]))
        .max(2.);
    limit.history = History::steps(vec![-1., -0.25, 0.], vec![2., 10.]);
    c.limits.push(limit);
    let s = solve(&c);
    assert!((s.unit_flow[0][0] - 6.).abs() < 1e-5);
    assert!((s.unit_flow[0][1] - 8.).abs() < 1e-5);
}
#[test]
fn a_period_crossing_the_start_uses_the_complete_flow_history() {
    // Unless the limit has a history of its own, that of the unit counts.
    let history = History::steps(vec![-1., -0.25, 0.], vec![2., 10.]);
    for own in [true, false] {
        let mut c = case();
        let mut limit = gauge().between(-0.5, 1.5).max(3.);
        if own {
            limit.history = history.clone();
        } else {
            let past = &mut c.system.units[0].history;
            *past = UnitHistory::running(0., 1.);
            past.flow = history.clone();
        }
        c.limits.push(limit);
        let s = solve(&c);
        assert!((s.unit_flow[0][0] - 2.5).abs() < 1e-5);
        assert!((s.unit_flow[0][1] - 1.).abs() < 1e-5);
    }
}
#[test]
fn observations_retain_signed_tunnel_flow() {
    let mut c = case();
    c.system.units.clear();
    c.system.plants.clear();
    crate::free_units(&mut c);
    c.system
        .tunnels
        .push(Tunnel::new("Link", "Sea", "Lake", 10., Element::loss(6.25)));
    c.limits.push(
        Limit::new("Gauge", Quantity::flow("Link"))
            .min(-5.)
            .max(-3.),
    );
    let s = solve(&c);
    assert!(s.limits[0].values.iter().all(|q| (*q + 4.).abs() < 1e-6));
}
#[test]
fn observed_inflow_and_limits_can_change_in_time() {
    let mut c = case();
    c.limits.push(
        Limit::new(
            "Gauge",
            Quantity::Flow {
                through: vec!["Unit".into()],
                arriving: vec![],
                inflow: Series::steps(vec![0., 1.], vec![3., 5.]),
            },
        )
        .max(Series::steps(vec![0., 1.], vec![10., 12.])),
    );
    let s = solve(&c);
    assert!((s.unit_flow[0][0] - 7.).abs() < 1e-5);
    assert!((s.unit_flow[0][1] - 7.).abs() < 1e-5);
    let values = &s.limits[1].values;
    assert!((values[0] - 10.).abs() < 1e-5 && (values[1] - 12.).abs() < 1e-5);
}
#[test]
fn missing_history_duplicate_flows_and_unfinished_windows_are_rejected() {
    for limit in [
        gauge()
            .measure(Measure::Change)
            .window(Window::Rolling(1.))
            .max(1.),
        Limit::new("Twice", Quantity::flows(["Unit", "Unit"])).max(1.),
        gauge().between(0., 4.).max(10.),
        // More than the unit can pass.
        gauge().between(0., 3.).min(21.),
    ] {
        let mut c = case();
        c.limits.push(limit.clone());
        assert!(SchedulingProblem::new(&c).is_err(), "{limit:?}");
    }
}

#[test]
fn a_rolling_mean_limits_every_window_of_its_length() {
    let mut c = case();
    c.grid = vec![0., 1., 2., 3., 4.];
    c.prices = Series::on_grid(&c.grid, vec![100., 90., 10., 80.]);
    crate::prescribe(&mut c, "Unit", vec![true; 4]);
    c.system.units[0].history = UnitHistory::running(0., 2.);
    c.system.units[0].history.flow = History::steps(vec![-2., 0.], vec![6.]);
    c.limits.push(gauge().window(Window::Rolling(2.)).max(8.));
    let s = solve(&c);
    // Two hours together pass at most 16: 10 after the past 6, then 6. The
    // cheap hour runs at the least flow, which leaves 15 to the last one.
    for (q, wanted) in s.unit_flow[0].iter().zip([10., 6., 1., 15.]) {
        assert!((q - wanted).abs() < 1e-4, "{:?}", s.unit_flow[0]);
    }
}

#[test]
fn a_limit_on_one_object_can_depend_on_the_operation_of_another() {
    // At least 6 m³/s passes the gate while the unit runs, and none otherwise
    // because the water has a value.
    let mut c = case();
    crate::free_units(&mut c);
    c.prices = Series::on_grid(&c.grid, vec![100., -100.]);
    c.system.reservoirs[0].water_value = 0.001;
    let mut gate = Tunnel::new("Bypass", "Lake", "Sea", 10., Element::loss_gate(1.));
    gate.gate = Some(Gate::between(0.05, 1.).or_shut());
    c.system.tunnels.push(gate);
    c.limits.push(
        Limit::new("Bypass while running", Quantity::flow("Bypass"))
            .min(6.)
            .while_running("Unit"),
    );
    let s = solve(&c);
    assert_eq!(s.commitment[0], vec![true, false]);
    assert!(
        (s.tunnel_flow[0][0] - 6.).abs() < 1e-4,
        "{:?}",
        s.tunnel_flow
    );
    assert!(s.tunnel_flow[0][1].abs() < 1e-4);
}

/// The unit and a bypass gate under limits of every form.
fn limited_case() -> ScheduleCase {
    let mut c = case();
    crate::free_units(&mut c);
    c.prices = Series::on_grid(&c.grid, vec![100., 60.]);
    c.system.reservoirs[0].level = StorageCurve::Polynomial {
        reference_volume: 0.,
        elevation: 90.,
        slope: 2e-5,
        curvature: 0.,
    };
    c.system.reservoirs[0].water_value = 0.004;
    c.system.units[0].head = Bounds::new(80., 115.);
    c.system.units[0].history = UnitHistory::running(0., 1.);
    c.system.units[0].history.flow = History::steps(vec![-1., 0.], vec![9.]);
    let mut gate = Tunnel::new("Bypass", "Lake", "Sea", 10., Element::loss_gate(1.));
    gate.gate = Some(Gate::between(0.05, 1.).or_shut());
    c.system.tunnels.push(gate);
    crate::set_limits(&mut c, serde_json::from_value(serde_json::json!([
        { "name": "Bypass", "quantity": { "flow": { "through": ["Bypass"] } },
          "min": 2., "when": { "running": "Station" } },
        { "name": "Ramp", "quantity": { "flow": { "through": ["Unit"] } },
          "measure": "rate", "min": -4., "max": 6. },
        { "name": "Downstream", "quantity": { "flow": { "through": ["Bypass", "Station"] } },
          "min": 5., "max": { "value": 14., "price": 0.02, "allowance": 3. } },
        { "name": "Demand", "quantity": { "power": ["Station"] }, "window": { "periods": [0., 3.] },
          "min": { "value": { "times": [0.], "values": [12.] }, "price": 30. } },
        { "name": "Drawdown", "quantity": { "level": "Lake" }, "measure": "rate", "min": -1.1 },
        { "name": "Change", "quantity": { "storage": "Lake" }, "measure": "change",
          "window": { "periods": [0., 3.] }, "min": -130000. },
        { "name": "Final", "quantity": { "level": "Lake" }, "window": { "at": 3. },
          "min": { "value": 98., "price": 100. } },
        { "name": "Head", "quantity": { "head": { "from": "Lake", "to": "Sea" } },
          "min": 95., "when": { "running": "Unit" } },
        { "name": "Start", "quantity": { "head": { "from": "Lake", "to": "Sea" } },
          "min": 97., "when": { "starting": "Unit" } },
        { "name": "Observed", "quantity": { "power": ["Unit"] } }
    ]))
    .unwrap());
    c
}

#[test]
fn limits_of_every_form_hold_in_the_plan_and_its_bound() {
    let c = limited_case();
    let text = serde_json::to_string(&c.limits).unwrap();
    assert_eq!(serde_json::from_str::<Vec<Limit>>(&text).unwrap(), c.limits);
    let mut problem = SchedulingProblem::new(&c).unwrap();
    let options = SolveOptions {
        time_limit: 10.,
        ..Default::default()
    };
    let result = problem.solve_with_gap(&options, 1e-3).unwrap();
    let s = result.schedule;
    assert!(s.validation.feasible, "{:?}", s.validation);
    let (unit, bypass) = (&s.unit_flow[0], &s.tunnel_flow[0]);
    let mut volume = 0.;
    for t in 0..2 {
        assert!(bypass[t] >= 2. - 1e-5);
        let total = unit[t] + bypass[t];
        assert!((5. - 1e-5..=17. + 1e-5).contains(&total));
        assert!((s.limits[2].values[t] - total).abs() < 1e-6);
        volume += total * 3600. * (c.grid[t + 1] - c.grid[t]);
    }
    assert!(volume <= 130000. + 0.1);
    // Intervals centred half an hour before and after the start.
    assert!((unit[0] - 9.).abs() <= 6. + 1e-5);
    let energy = s.unit_power[0][0] + 2. * s.unit_power[0][1];
    assert!((s.limits[3].cost - 30. * (36. - energy).max(0.)).abs() < 1e-4);
    assert_eq!(s.limits[9].values, s.unit_power[0]);
    let costs: f64 = s.limits.iter().map(|l| l.cost).sum();
    let parts = problem.objective_components(&s).unwrap();
    assert!((parts.limit_cost - costs).abs() < 1e-8);
    assert!((parts.total() - s.objective).abs() < 1e-6);
}

#[test]
fn a_priced_period_continues_after_a_restart_with_the_same_total_cost() {
    let c = limited_case();
    let mut problem = SchedulingProblem::new(&c).unwrap();
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let full = problem.solve(&options).unwrap();
    // The change of storage since the start is unknown to the later case.
    assert!(
        problem
            .restart_case(&full, 1.)
            .and_then(|c| SchedulingProblem::new(&c).map(|_| ()))
            .is_err()
    );
    let mut c = c;
    c.limits.retain(|l| l.name != "Change");
    let mut problem = SchedulingProblem::new(&c).unwrap();
    let full = problem.solve(&options).unwrap();
    let next = problem.restart_case(&full, 1.).unwrap();
    let all = full.controls().unwrap();
    let last = |rows: &[Vec<f64>]| rows.iter().map(|row| vec![row[1]]).collect::<Vec<_>>();
    let suffix = SchedulingProblem::new(&next)
        .unwrap()
        .reconstruct(&Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![vec![all.commitment[0][1]]],
            unit_flow: last(&all.unit_flow),
            river_withdrawal: vec![],
            tunnel_opening: last(&all.tunnel_opening),
        })
        .unwrap();
    assert!(suffix.validation.feasible, "{:?}", suffix.validation);
    let find = |s: &Schedule, name: &str| s.limits.iter().find(|l| l.name == name).unwrap().clone();
    let (a, b) = (find(&full, "Demand"), find(&suffix, "Demand"));
    assert!((a.values[0] - b.values[0]).abs() < 1e-6 && (a.cost - b.cost).abs() < 1e-3);
}

#[test]
fn a_limit_pauses_where_it_is_infinite() {
    let free = {
        let mut c = limited_case();
        c.limits.clear();
        c
    };
    let schedule = |c: &ScheduleCase| {
        let options = SolveOptions {
            time_limit: 5.,
            ..Default::default()
        };
        SchedulingProblem::new(c).unwrap().solve(&options).unwrap()
    };
    // Limits of every form that never apply leave the schedule free.
    let mut paused = limited_case();
    for limit in &mut paused.limits {
        for (side, infinity) in [
            (&mut limit.min, f64::NEG_INFINITY),
            (&mut limit.max, f64::INFINITY),
        ] {
            if let Some(side) = side {
                side.value = Series::steps(vec![0., 1.], vec![infinity; 2]);
            }
        }
    }
    let text = serde_json::to_string(&paused.limits).unwrap();
    assert!(text.contains("null"));
    assert_eq!(
        serde_json::from_str::<Vec<Limit>>(&text).unwrap(),
        paused.limits
    );
    let (a, b) = (schedule(&free), schedule(&paused));
    assert!(b.validation.feasible);
    assert!((a.objective - b.objective).abs() < 1e-3 * a.objective.abs());
    assert!(b.limits.iter().all(|l| l.cost == 0.));

    // A maximum of the first interval only, and a period that includes a pause.
    let mut c = free.clone();
    let through = serde_json::json!({ "flow": { "through": ["Unit", "Bypass"] } });
    crate::set_limits(
        &mut c,
        serde_json::from_value(serde_json::json!([
            { "name": "First", "quantity": through,
              "max": { "times": [0., 1.], "values": [6., null] } },
            { "name": "Period", "quantity": through, "window": { "periods": [0., 3.] },
              "max": { "value": { "times": [0., 1.], "values": [0., null] }, "price": 9. } }
        ]))
        .unwrap(),
    );
    let s = schedule(&c);
    let total = |t: usize| s.unit_flow[0][t] + s.tunnel_flow[0][t];
    assert!(total(0) <= 6. + 1e-5);
    assert!(total(1) > 6.5);
    assert_eq!(s.limits[1].cost, 0.);

    // Infinity has one direction, and nothing else may be missing.
    c.limits[0].min = Some(f64::INFINITY.into());
    assert!(SchedulingProblem::new(&c).is_err());
    c.limits[0].min = None;
    c.prices = serde_json::from_str(r#"{ "times": [0, 1], "values": [50, null] }"#).unwrap();
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn a_pause_lifts_a_level_range_from_its_whole_period() {
    let earned = |max: Series| {
        let mut c = case();
        c.system.reservoirs[0].level = StorageCurve::Polynomial {
            reference_volume: 5e5,
            elevation: 100.,
            slope: 1e-5,
            curvature: 0.,
        };
        let range = Limit::new("Range", Quantity::level("Lake"))
            .measure(Measure::Range)
            .between(0., 3.)
            .max(LimitValue::from(max));
        crate::set_limits(&mut c, vec![range]);
        solve(&c).objective
    };
    let (free, held) = (earned(1e3.into()), earned(0.9.into()));
    assert!(held < free - 1.);
    for values in [[0.9, f64::INFINITY], [f64::INFINITY, 0.9]] {
        let paused = earned(Series::steps(vec![0., 1.], values.to_vec()));
        assert!((paused - free).abs() < 1e-3 * free.abs());
    }
}

#[test]
fn a_horizon_can_follow_the_end_of_another() {
    let c = case();
    let problem = SchedulingProblem::new(&c).unwrap();
    let day = solve(&c);
    let end = *c.grid.last().unwrap();
    assert!(problem.restart_case(&day, end).is_err());
    let mut next = problem.carry_out(&day, end).unwrap();
    assert_eq!(next.grid, [end]);
    let lake = &next.system.reservoirs[0];
    assert_eq!(lake.initial_storage, *day.storage[0].last().unwrap());
    let flow = &next.system.units[0].history.flow;
    assert_eq!(flow.times.last(), Some(&end));
    next.grid = c.grid.iter().map(|t| t + end).collect();
    next.prices = Series::on_grid(&next.grid, vec![50.; next.grid.len() - 1]);
    assert!(solve(&next).validation.feasible);
}

#[test]
fn json_leaves_out_a_side_that_never_limits() {
    let limit = gauge().min(3.).max(LimitValue::priced(f64::INFINITY, 5.));
    let text = serde_json::to_string(&limit).unwrap();
    let read: Limit = serde_json::from_str(&text).unwrap();
    assert_eq!((read.min, read.max), (limit.min, None));
}

/// A bound that a feasible plan exceeds is an error of `bounded_report`.
fn best(c: &ScheduleCase) -> f64 {
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let problem = SchedulingProblem::new(c).unwrap();
    match problem.bounded_report(&options, 1e-3).unwrap().outcome {
        BoundedOutcome::Verified(plan) => plan.bound.upper_bound,
        BoundedOutcome::Unverified { .. } => panic!("no plan within the gap"),
    }
}

#[test]
fn more_past_flow_than_a_unit_can_pass_today_leaves_the_plan_free() {
    // The unit passes at most 20 m³/s now, but passed 60 m³/s. In a window of
    // four past hours and one coming hour, the mean is 48 m³/s or more.
    let mut c = case();
    c.system.units[0].history.flow = History::steps(vec![-4., 0.], vec![60.]);
    let window = || gauge().between(-4., 1.);
    let free = solve(&c).objective;
    let cheap = 1e-6;
    c.limits.push(window().max(LimitValue::priced(15., cheap)));
    let s = solve(&c);
    let outcome = s.limits.last().unwrap();
    assert!((outcome.values[0] - (4. * 60. + 20.) / 5.).abs() < 1e-6);
    let cost = cheap * (outcome.values[0] - 15.) * 5. * 3600.;
    assert!((s.objective - (free - cost)).abs() < 1e-3 * free);
    assert!(best(&c) >= s.objective - 1e-6);

    // Every plan meets this minimum, although 45 m³/s is not possible now.
    *c.limits.last_mut().unwrap() = window().min(45.);
    assert!((solve(&c).objective - free).abs() < 1e-3 * free);

    // The first change from the flood is large but can be bought.
    let change = gauge().measure(Measure::Change);
    *c.limits.last_mut().unwrap() = change.equal(LimitValue::priced(0., 1.));
    let s = solve(&c);
    assert!(s.limits.last().unwrap().deviations[0] <= -40. + 1e-6);
    assert!(best(&c) >= s.objective - 1e-6);
}

#[test]
fn the_history_of_a_rate_limit_replaces_that_of_the_unit() {
    let mut c = case();
    c.system.units[0].history.flow = History::steps(vec![-1., 0.], vec![20.]);
    let history = History::steps(vec![-1., 0.], vec![7.]);
    let mut rate = gauge().measure(Measure::Rate).min(-2.).max(2.);
    rate.history = history;
    c.limits.push(rate);
    let s = solve(&c);
    assert!((s.unit_flow[0][0] - 9.).abs() < 1e-5, "{:?}", s.unit_flow);
}

#[test]
fn a_limit_keeps_its_history_through_a_restart_when_no_window_needs_it() {
    let history = History::steps(vec![-4., 0.], vec![7.]);
    for always in [false, true] {
        let mut c = case();
        let mut limit = gauge().min(3.);
        if always {
            limit = limit.always();
        }
        limit.history = history.clone();
        c.limits.push(limit);
        let mut problem = SchedulingProblem::new(&c).unwrap();
        problem.solve(&SolveOptions::default()).unwrap();
        problem.advance(1.).unwrap();
        let past = &problem.case().limits.last().unwrap().history;
        assert_eq!(past.times.last(), Some(&1.));
    }
}

#[test]
fn limits_that_state_nothing_are_rejected() {
    let error = |limit: Limit| {
        let mut c = case();
        c.system.units[0].history.flow = History::steps(vec![-4., 0.], vec![7.]);
        c.limits.push(limit);
        SchedulingProblem::new(&c).err().unwrap().to_string()
    };
    let storage = Limit::new("Storage", Quantity::storage("Lake"));
    assert!(error(storage.at(240.).min(5e5)).contains("after the horizon"));
    assert!(error(gauge().between(24., 48.).min(5.)).contains("within the horizon"));
    let change = gauge().measure(Measure::Change);
    assert!(error(change.between(0., 1.).max(5.)).contains("two periods"));
    let late = Series::steps(vec![0.], vec![1.]);
    let priced = gauge().between(-4., 1.).min(LimitValue::priced(30., late));
    assert!(error(priced).contains("a price needs a value"));

    let read = |min: &str| {
        let text = format!(r#"{{"name":"L","quantity":{{"storage":"Lake"}},"min":{min}}}"#);
        serde_json::from_str::<Limit>(&text)
    };
    assert!(read(r#"{"value":5,"price":1,"allowance":2}"#).is_ok());
    assert!(read(r#"{"value":5,"price":1,"allowence":2}"#).is_err());
    let unpriced = read(r#"{"value":5,"allowance":2}"#).unwrap();
    assert!(error(unpriced).contains("an allowance needs a price"));
}
