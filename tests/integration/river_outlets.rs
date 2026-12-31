use crate::support::*;
use straum::*;
fn reservoir(name: &str, head: f64, volume: f64, slope: f64) -> Reservoir {
    Reservoir {
        storage: Bounds::new(0., 2e6),
        initial_storage: volume,
        ..lake(
            name,
            StorageCurve::Polynomial {
                reference_volume: volume,
                elevation: head,
                slope,
                curvature: 0.,
            },
        )
    }
}
fn river(source: &str, target: &str) -> River {
    crate::support::river("Reach", source, target, 100.)
}
fn case(reservoirs: Vec<Reservoir>, r: River) -> ScheduleCase {
    ScheduleCase::new(
        HydroSystem {
            reservoirs,
            boundaries: vec![sea(0.)],
            rivers: vec![r],
            ..Default::default()
        },
        vec![0., 0.5, 1.5],
        vec![0.; 2],
    )
}
/// Water falls through an element into a river that starts below it.
fn outlet(source: &str, target: &str, element: Element) -> (Tunnel, River) {
    let gated = match &element {
        Element::Opening { movable, .. } => *movable,
        Element::Rating { openings, .. } => openings.len() > 1,
        _ => false,
    };
    let passage = Passage::new(vec![element]);
    let mut tunnel = Tunnel::new("Outlet", source, "Reach", 100., passage);
    tunnel.gate = gated.then(|| Gate::between(0., 1.));
    (tunnel, river("Below the outlet", target))
}
fn outlet_case(reservoirs: Vec<Reservoir>, (tunnel, river): (Tunnel, River)) -> ScheduleCase {
    let mut c = case(reservoirs, river);
    c.system.tunnels.push(tunnel);
    c
}
/// Let the gate follow a course. Without a passage the withdrawal is this share
/// of the capacity left by an inflow of 3 m³/s.
fn gate(c: &mut ScheduleCase, values: Vec<f64>) {
    let (quantity, values) = if let Some(tunnel) = c.system.tunnels.first_mut() {
        tunnel.gate = Some(Gate::between(0., 1.));
        (Quantity::opening("Outlet"), values)
    } else {
        let release = values.iter().map(|b| 3. + 97. * b).collect();
        (Quantity::flow("Reach"), release)
    };
    c.limits
        .push(Limit::new("Course", quantity).equal(Series::steps(vec![0., 0.5], values)));
}
/// Every released cubic metre costs `price`.
fn charge(river: &str, price: f64) -> Limit {
    Limit::new(format!("{river} use"), Quantity::flow(river)).max(LimitValue::priced(0., price))
}
/// `Q = 2 √(H − 90)`: a short pipe with a constant loss factor.
fn pipe(floor: f64) -> Element {
    Element::reach_with_loss(floor, Section::rectangle(1., 1e-4).unwrap(), 0.25)
}
/// `Q = √(2g/3) µ w (H − floor)^1.5` over a crest 0.1 m wide.
fn crest(floor: f64) -> Element {
    Element::opening(floor, Section::channel(0.1).unwrap())
}
#[test]
fn outlets_follow_levels_and_gate_schedules_without_losing_natural_inflow() {
    let levels = TableCurve::new(vec![80., 100., 120.], vec![1., 8., 12.]).unwrap();
    let dry = TableCurve::new(vec![80., 120.], vec![0., 0.]).unwrap();
    let gate_rating = Element::gate_with_rating(vec![0., 1.], vec![dry, levels.clone()]);
    type Law = Box<dyn Fn(f64, f64) -> f64>;
    let cases: [(Option<Element>, bool, Law); 5] = [
        (None, true, Box::new(|_, b| b * (100. - 3.))),
        (
            Some(gate_rating),
            true,
            Box::new({
                let levels = levels.clone();
                move |h, b| b * levels.value(h).unwrap()
            }),
        ),
        (
            Some(Element::rating(levels.clone())),
            false,
            Box::new(move |h, _| levels.value(h).unwrap()),
        ),
        (
            Some(pipe(90.)),
            false,
            Box::new(|h, _| 2. * (h - 90. - 1e-4 * 0.5).sqrt()),
        ),
        (
            Some(crest(90.)),
            false,
            Box::new(|h, _| {
                let passage = Passage::new(vec![crest(90.)]);
                let one = passage.free_discharge(1., 91.).unwrap();
                one * (h - 90_f64).powf(1.5)
            }),
        ),
    ];
    for (element, gated, law) in cases {
        let lakes = vec![reservoir("Lake", 105., 1e6, 1e-5)];
        let falls = element.is_some();
        let mut c = match element {
            Some(element) => outlet_case(lakes, outlet("Lake", "Sea", element)),
            None => case(lakes, river("Lake", "Sea")),
        };
        c.system.rivers[0].inflow = 3.0.into();
        if gated {
            gate(&mut c, vec![0., 0.6]);
        }
        let s = solve(&c);
        let flow = if falls {
            &s.tunnel_flow
        } else {
            &s.river_withdrawal
        };
        for t in 0..2 {
            let q = law(s.head[0][t], if gated { [0., 0.6][t] } else { 1. });
            assert!((flow[0][t] - q).abs() < 1e-4, "{q}");
            let q = flow[0][t];
            let seconds = 3600. * (c.grid[t + 1] - c.grid[t]);
            assert!((s.river_release[0][t] - q - 3.).abs() < 1e-6);
            assert!((s.river_arrival_volume[0][t] - seconds * s.river_release[0][t]).abs() < 1e-5);
            assert!((s.storage[0][t + 1] - s.storage[0][t] + seconds * q).abs() < 1e-4);
        }
    }
}
#[test]
fn dry_outlets_have_zero_discharge() {
    for element in [pipe(120.), crest(120.)] {
        let c = outlet_case(
            vec![reservoir("Lake", 100., 1e6, 1e-5)],
            outlet("Lake", "Sea", element),
        );
        let s = solve(&c);
        assert!(s.tunnel_flow[0].iter().all(|q| q.abs() < 1e-7));
    }
}
/// A gate that narrows the section of a sluice. The planned opening must give
/// the required release, and the bound must hold and close.
#[test]
fn a_sluice_gate_opens_as_far_as_the_required_release_needs() {
    let sluice = Element::gate(100., Section::rectangle(2., 1.5).unwrap());
    let passage = Passage::new(vec![sluice.clone()]);
    let mut c = outlet_case(
        vec![reservoir("Lake", 105., 1e6, 0.)],
        outlet("Lake", "Sea", sluice),
    );
    c.system.reservoirs[0].water_value = 0.001;
    c.limits
        .push(Limit::new("Least release", Quantity::flow("Reach")).min(8.));
    let options = SolveOptions::default();
    let result = Problem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-3),
            ..options.clone()
        })
        .unwrap()
        .reached(1e-3);
    let s = result.schedule;
    for t in 0..2 {
        let opening = s.tunnel_opening[0][t];
        assert!(0.1 < opening && opening < 0.9, "{opening}");
        assert!((s.river_release[0][t] - 8.).abs() < 1e-4);
        let q = passage.free_discharge(opening, 105.).unwrap();
        assert!((q - 8.).abs() < 1e-4, "{q}");
    }
    let upper = result.bound.upper_bound;
    assert!(upper >= s.objective - 1e-6 && upper - s.objective < 0.05);
}
#[test]
fn an_outlet_into_a_river_cannot_return_water() {
    let mut c = outlet_case(
        vec![reservoir("Lake", 105., 1e6, 0.)],
        outlet("Lake", "Sea", crest(100.)),
    );
    let back = Limit::new("Return", Quantity::flow("Outlet")).max(-1.);
    c.limits.push(back.window(Window::Intervals));
    let error = Problem::new(&c).err().unwrap().to_string();
    assert!(error.contains("no possible value"), "{error}");
}
#[test]
fn outlets_that_cannot_describe_the_release_are_rejected() {
    let lakes = || vec![reservoir("Lake", 105., 1e6, 0.)];
    let rejected = |r: (Tunnel, River)| Problem::new(&outlet_case(lakes(), r)).is_err();
    let rating = |low: f64| TableCurve::new(vec![low, 120.], vec![0., 9.]).unwrap();
    assert!(!rejected(outlet(
        "Lake",
        "Sea",
        Element::rating(rating(100.))
    )));
    // The lake can be lower than the rating states.
    assert!(rejected(outlet(
        "Lake",
        "Sea",
        Element::rating(rating(105.5))
    )));
    // Without a gate, the passage cannot be closed.
    let mut closed = outlet("Lake", "Sea", crest(100.));
    closed.0.gate = Some(Gate::between(0., 0.5));
    assert!(rejected(closed));
    // Water cannot fall freely from an element without a floor.
    let loss = Element::gate_with_loss(vec![0.5, 1.], vec![0.2, 0.1]).unwrap();
    let mut open = outlet("Lake", "Sea", loss);
    open.0.gate = Some(Gate::between(0.5, 1.));
    assert!(rejected(open));
}
/// Inflow would lift the lake above its spillway crest. A cheap outlet can
/// release it, but only if the plan foresees the spill and the dispatch does
/// not mistake a falling level for negative spill.
#[test]
fn a_cheap_outlet_opens_before_the_lake_spills() {
    let rating = TableCurve::new(vec![80., 101., 102.], vec![0., 0., 60.]).unwrap();
    let (mut spillway, mut below) = outlet("Lake", "Sea", Element::rating(rating));
    below.name = "Spillway".into();
    spillway.target.clone_from(&below.name);
    let bypass = river("Lake", "Sea");
    let hours = 6;
    for volume in [1.8e6, 1.95e6] {
        // Level 100 m at 1.8 hm³, crest at 1.9 hm³, limit at 2 hm³.
        let mut lake = reservoir("Lake", 100., 1.8e6, 1e-5);
        lake.initial_storage = volume;
        let mut c = case(vec![lake], bypass.clone());
        c.system.rivers.push(below.clone());
        c.system.tunnels.push(spillway.clone());
        c.limits = vec![
            charge("Spillway", 1000. / 3600.),
            charge("Reach", 10. / 3600.),
        ];
        c.grid = (0..=hours).map(f64::from).collect();
        c.prices = Series::on_grid(&c.grid, vec![0.; hours as usize]);
        set_inflow(&mut c, "Lake", vec![30.; hours as usize]);
        let s = solve(&c);
        // Released volumes in m³/s·h.
        let [bypassed, spilled] = [&s.river_withdrawal[0], &s.tunnel_flow[0]].map(|flow| {
            let steps = s.grid.windows(2).zip(flow);
            steps.map(|(t, q)| q * (t[1] - t[0])).sum::<f64>()
        });
        if volume < 1.9e6 {
            // At most 0.1 hm³ of the inflow can stay below the crest, or a
            // little more if the lake passes the crest during the last step.
            let excess = 30. * f64::from(hours) - 1e5 / 3600.;
            assert!(spilled < 0.05, "{spilled}");
            assert!(
                (0.9 * excess..1.01 * excess).contains(&bypassed),
                "{bypassed}"
            );
        } else {
            // Above the crest from the start, so the first hours spill.
            assert!(spilled > 0.);
            assert!(s.tunnel_flow[0].iter().all(|&q| q >= -1e-9));
            assert!(spilled < 0.2 * bypassed, "{spilled} {bypassed}");
        }
    }
}
/// The bypass draws the lake below the crest within a quarter of an hour, so the
/// mean levels of the first hour and half hour are both below it. The replay
/// must still see the spill of these minutes.
#[test]
fn a_replay_finds_a_spill_that_ends_early_in_a_step() {
    let rating = TableCurve::new(vec![80., 101., 102.], vec![0., 0., 60.]).unwrap();
    // Level 101.5 m at 1.95 hm³, crest at 1.9 hm³.
    let lake = reservoir("Lake", 101.5, 1.95e6, 1e-5);
    let mut c = outlet_case(vec![lake], outlet("Lake", "Sea", Element::rating(rating)));
    let mut bypass = river("Lake", "Sea");
    bypass.name = "Bypass".into();
    c.system.rivers.push(bypass);
    let hours = 2;
    c.grid = vec![0., 1., 2.];
    c.prices = Series::on_grid(&c.grid, vec![0.; hours]);
    let problem = Problem::new(&c).unwrap();
    let plan = Controls {
        river_withdrawal: vec![vec![0.; hours], vec![100.; hours]],
        tunnel_opening: vec![vec![1.; hours]],
        ..Default::default()
    };
    let coarse = problem.reconstruct(&plan).unwrap();
    assert_eq!(coarse.tunnel_flow[0][0], 0.);
    let accuracy = TimeAccuracy::default();
    let (_, error) = problem.validate_replay(&coarse, &accuracy).unwrap();
    assert!(!error.converged(), "{error:?}");
}

/// A lake that starts half a metre above its crest releases 30 m³/s, whatever
/// the plan. An upper bound on income must charge for this spill.
#[test]
fn the_bound_charges_for_spill_forced_by_the_level() {
    let rating = TableCurve::new(vec![80., 101., 102.], vec![0., 0., 60.]).unwrap();
    let spillway = outlet("Lake", "Sea", Element::rating(rating));
    // Level 101.5 m at 1.95 hm³, crest at 1.9 hm³.
    let mut c = outlet_case(vec![reservoir("Lake", 101.5, 1.95e6, 1e-5)], spillway);
    c.limits = vec![charge("Reach", 1000. / 3600.)];
    c.grid = vec![0., 1., 2.];
    let options = SolveOptions::default();
    let result = Problem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            max_relative_gap: Some(0.1),
            ..options.clone()
        })
        .unwrap()
        .reached(0.1);
    // The level falls so fast that the hourly steps of the bound miss part of
    // the income, so compare the bound with the plan on the same steps.
    let (bound, income) = (result.bound.upper_bound, result.bound.value_on_case_steps);
    let income = income.unwrap();
    assert!(income < -5000., "{income}");
    assert!(bound >= income - 1e-6, "{bound} {income}");
}
/// A channel between two lakes, known by its flow at measured differences of
/// the levels. It is a tunnel whose only loss is measured.
fn channel(reference: ReferenceLevel, flow: &[f64]) -> Tunnel {
    let curves: Vec<_> = flow
        .iter()
        .map(|&q| TableCurve::new(vec![-20., 0., 20.], vec![-q, 0., q]).unwrap())
        .collect();
    let levels = [80., 120.][..flow.len()].to_vec();
    let element = Element::channel_with_flow(reference, levels, &curves).unwrap();
    Tunnel::new("Channel", "A", "B", 8., Passage::new(vec![element]))
}
fn lakes(a: f64, tunnel: Tunnel) -> ScheduleCase {
    let lakes = vec![
        reservoir("A", a, 1e6, 1e-5),
        reservoir("B", 100., 1e6, 2e-5),
    ];
    let mut c = case(lakes, river("A", "Sea"));
    c.system.rivers.clear();
    c.system.tunnels.push(tunnel);
    c
}
#[test]
fn channels_follow_signed_level_differences_and_conserve_water_in_both_directions() {
    for direction in [-1., 0., 1.] {
        for reference in [ReferenceLevel::Upstream, ReferenceLevel::Downstream] {
            let c = lakes(100. + 10. * direction, channel(reference, &[8., 16.]));
            let s = solve(&c);
            for t in 0..2 {
                let (a, b) = (s.head[0][t], s.head[1][t]);
                let h = match reference {
                    ReferenceLevel::Upstream => a,
                    ReferenceLevel::Downstream => b,
                };
                // 20 m lose 8 m³/s at a level of 80 m and 16 m³/s at 120 m.
                let share = (h - 80.) / 40.;
                let loss = 20. / 8. * (1. - share) + 20. / 16. * share;
                let q = s.tunnel_flow[0][t];
                assert!((a - b - loss * q).abs() < 1e-5, "{a} {b} {q}");
                assert!((s.storage[0][t + 1] + s.storage[1][t + 1] - 2e6).abs() < 1e-4);
                assert!(q * direction >= -1e-7);
            }
        }
    }
}
#[test]
fn channel_measurements_that_are_not_a_loss_are_rejected() {
    // Flow must rise with the level difference.
    let falling = TableCurve::new(vec![-1., 0., 1.], vec![1., 0., 2.]).unwrap();
    let reference = ReferenceLevel::Upstream;
    assert!(Element::channel_with_flow(reference, vec![100.], &[falling]).is_err());
    // Water would flow between equal levels.
    let offset = TableCurve::new(vec![-20., 20.], vec![-7., 9.]).unwrap();
    let element = Element::channel_with_flow(reference, vec![100.], &[offset]).unwrap();
    let mut tunnel = channel(reference, &[8.]);
    tunnel.passage = Passage::new(vec![element]);
    assert!(Problem::new(&lakes(101., tunnel)).is_err());
    // The capacity exceeds the measured flows.
    let mut tunnel = channel(reference, &[8.]);
    assert!(Problem::new(&lakes(101., tunnel.clone())).is_ok());
    tunnel.capacity = 9.;
    assert!(Problem::new(&lakes(101., tunnel)).is_err());
}

#[test]
fn minimum_release_includes_natural_water_before_reservoir_withdrawal() {
    let mut c = case(vec![reservoir("Lake", 100., 1e6, 0.)], river("Lake", "Sea"));
    c.system.reservoirs[0].water_value = 0.001;
    c.system.rivers[0].inflow = 1.0.into();
    c.limits.push(
        Limit::new("Least release", Quantity::flow("Reach"))
            .min(Series::steps(vec![0., 0.5], vec![2., 5.])),
    );
    let s = solve(&c);
    assert!((s.river_release[0][0] - 2.).abs() < 1e-5);
    assert!((s.river_release[0][1] - 5.).abs() < 1e-5);
    assert!((s.river_withdrawal[0][0] - 1.).abs() < 1e-5);
    assert!((s.river_withdrawal[0][1] - 4.).abs() < 1e-5);

    let result = Problem::new(&c)
        .unwrap()
        .solve(&with_gap(1e-5))
        .unwrap()
        .reached(1e-5);
    let withdrawn = &result.schedule.controls().unwrap().river_withdrawal[0];
    assert!((withdrawn[0] - 1.).abs() < 1e-4);
    assert!((withdrawn[1] - 4.).abs() < 1e-4);
}
#[test]
fn priced_release_deficits_trade_missing_volume_against_stored_water() {
    let mut c = case(vec![reservoir("Lake", 100., 1e6, 0.)], river("Lake", "Sea"));
    c.system.reservoirs[0].water_value = 0.001;
    c.system.rivers[0].inflow = 1.0.into();
    let least = |first: f64| {
        let price = Series::steps(vec![0., 0.5], vec![first, 0.002]);
        Limit::new("Least release", Quantity::flow("Reach")).min(LimitValue::priced(3., price))
    };
    c.limits.push(least(0.0001));
    let schedule = solve(&c);
    assert!((schedule.river_release[0][0] - 1.).abs() < 1e-5);
    assert!((schedule.river_release[0][1] - 3.).abs() < 1e-5);
    assert!((schedule.limits[0].deviations[0] + 2.).abs() < 2e-5);
    assert!(schedule.limits[0].deviations[1].abs() < 1e-5);
    assert!((schedule.limits[0].cost - 0.36).abs() < 1e-4);
    let expected = -0.36 - 0.001 * 2. * (c.grid[2] - c.grid[1]) * 3600.;
    assert!((schedule.objective - expected).abs() < 1e-4);
    let fine = replay_finer(&Problem::new(&c).unwrap(), &schedule);
    assert!((fine.limits[0].cost - schedule.limits[0].cost).abs() < 1e-8);
    c.limits[0] = least(-0.01);
    assert!(rejected(&c));
}

#[test]
fn a_river_junction_release_minimum_is_an_interval_average() {
    let mut c = case(
        vec![reservoir("Lake", 100., 1e6, 0.)],
        river("Lake", "Join"),
    );
    c.grid = vec![0., 1., 2.];
    c.prices = Series::on_grid(&c.grid, vec![0.; 2]);
    c.system.reservoirs[0].water_value = 0.001;
    c.system.rivers[0].name = "Upper".into();
    c.system.rivers[0].capacity = 10.;
    c.system.rivers[0].transport = RiverTransport::Fixed { delay: 0.5 };
    let mut lower = river("Join", "Sea");
    lower.name = "Lower".into();
    lower.capacity = 10.;
    c.system.rivers.push(lower);
    c.limits.push(
        Limit::new("Least release", Quantity::flow("Lower"))
            .min(Series::steps(vec![0., 1.], vec![2., 0.])),
    );
    let s = solve(&c);
    assert!((s.river_withdrawal[0][0] - 4.).abs() < 1e-5);
    assert!(s.river_withdrawal[0][1].abs() < 1e-5);
    assert!((s.river_release[1][0] - 2.).abs() < 1e-5);
    c.limits[0].min = Some(11.0.into());
    assert!(rejected(&c));
}

/// A gate that rises from the sill, so a higher gate lets less water over it.
/// It is open (1) at 0 m and shut (0) at 2 m. Ratings at 2, 1 and 0 m have
/// different levels and are not proportional.
fn rising_gate(middle: [f64; 3]) -> Element {
    Element::gate_with_rating(
        vec![0., 0.5, 1.],
        vec![
            TableCurve::new(vec![100., 102., 106., 110.], vec![2., 4., 10., 30.]).unwrap(),
            TableCurve::new(vec![100., 108., 110.], middle.to_vec()).unwrap(),
            TableCurve::new(vec![100., 104., 110.], vec![3., 20., 80.]).unwrap(),
        ],
    )
}

#[test]
fn gate_ratings_hold_at_each_opening_and_interpolate_between_openings() {
    let passage = Passage::new(vec![rising_gate([2.5, 30., 40.])]);
    let value = |opening, level| passage.free_discharge(opening, level).unwrap();
    // R(105, 0 m) = 30, R(105, 1 m) = 2.5 + 27.5 * 5/8, R(105, 2 m) = 8.5.
    let (low, middle, high) = (30., 2.5 + 27.5 * 5. / 8., 8.5);
    for (opening, expected) in [
        (1., low),
        (0.5, middle),
        (0., high),
        (0.875, 0.75 * low + 0.25 * middle),
        (0.375, 0.75 * middle + 0.25 * high),
    ] {
        assert!((value(opening, 105.) - expected).abs() < 1e-9);
    }
    // R(101, 1 m) = 5.9375 and R(101, 2 m) = 3.
    assert!((value(0.375, 101.) - (0.75 * 5.9375 + 0.25 * 3.)).abs() < 1e-9);
    assert!(passage.free_discharge(1.1, 105.).is_err());
    // It survives a JSON round trip. Unknown fields are rejected.
    let json = serde_json::to_string(&passage).unwrap();
    let back: Passage = serde_json::from_str(&json).unwrap();
    assert_eq!(serde_json::to_string(&back).unwrap(), json);
    let unknown = json.replace("\"openings\"", "\"heights\"");
    assert!(serde_json::from_str::<Passage>(&unknown).is_err());
}

#[test]
fn malformed_gate_ratings_are_rejected() {
    let curve = |low: f64, high: f64| TableCurve::new(vec![100., 110.], vec![low, high]).unwrap();
    let accepted = |openings: Vec<f64>, ratings: Vec<TableCurve>| {
        let gate = Element::gate_with_rating(openings, ratings);
        let lake = reservoir("Lake", 104., 1e6, 0.);
        Problem::new(&outlet_case(vec![lake], outlet("Lake", "Sea", gate))).is_ok()
    };
    assert!(accepted(vec![0., 1.], vec![curve(0., 5.), curve(0., 10.)]));
    // The gate can open to 1, which has no rating.
    assert!(!accepted(
        vec![0., 0.8],
        vec![curve(0., 5.), curve(0., 10.)]
    ));
    // Discharge falls with the opening.
    assert!(!accepted(vec![0., 1.], vec![curve(0., 10.), curve(0., 5.)]));
    // Discharge falls with the level.
    assert!(!accepted(vec![0., 1.], vec![curve(0., 5.), curve(10., 6.)]));
    // One rating is missing.
    assert!(!accepted(vec![0., 1.], vec![curve(0., 5.)]));
}

#[test]
fn a_closed_gate_keeps_its_overflow_rating_and_water_moves_once_between_reservoirs() {
    let element = rising_gate([2.5, 30., 40.]);
    let passage = Passage::new(vec![element.clone()]);
    let mut c = outlet_case(
        vec![
            reservoir("Upper", 105., 1e6, 2e-6),
            reservoir("Lower", 90., 1e6, 1e-5),
        ],
        outlet("Upper", "Lower", element),
    );
    c.system.rivers[0].transport = RiverTransport::Fixed { delay: 0.75 };
    gate(&mut c, vec![0., 0.375]);
    let s = solve(&c);
    for t in 0..2 {
        let opening = [0., 0.375][t];
        let q = passage.free_discharge(opening, s.head[0][t]).unwrap();
        assert!((s.tunnel_flow[0][t] - q).abs() < 1e-6);
    }
    // The closed (2 m) gate still overflows: R(105, 2 m) = 8.5 m³/s.
    assert!(s.tunnel_flow[0][0] > 8.);
    let released = s.storage[0][0] - s.storage[0][2];
    let received = s.storage[1][2] - s.storage[1][0];
    let in_transit = *s.river_storage[0].last().unwrap();
    assert!(in_transit > 1.);
    assert!((released - received - in_transit).abs() < 1e-3);
    let withdrawn: f64 = (0..2)
        .map(|t| s.tunnel_flow[0][t] * 3600. * (c.grid[t + 1] - c.grid[t]))
        .sum();
    assert!((released - withdrawn).abs() < 1e-3);
    replay_finer(&Problem::new(&c).unwrap(), &s);
}

#[test]
fn the_optimized_opening_follows_the_intermediate_rating() {
    // A valued lake must release 15 m³/s at a constant 105 m level. The lowest
    // release that meets it lies where R(105, b) = 15. The 0 m and 2 m ratings
    // are unchanged between the two cases.
    let opening = |middle: [f64; 3]| {
        let mut c = outlet_case(
            vec![reservoir("Lake", 105., 1e6, 0.)],
            outlet("Lake", "Sea", rising_gate(middle)),
        );
        c.system.reservoirs[0].water_value = 0.001;
        c.limits
            .push(Limit::new("Least release", Quantity::flow("Reach")).min(15.));
        let s = solve(&c);
        replay_finer(&Problem::new(&c).unwrap(), &s);
        for t in 0..2 {
            assert!((s.river_release[0][t] - 15.).abs() < 1e-5);
        }
        // The objective bound reads the same rating family.
        let bounded = Problem::new(&c)
            .unwrap()
            .solve(&with_gap(1e-4))
            .unwrap()
            .reached(1e-4);
        let upper = bounded.bound.upper_bound;
        assert!(
            upper >= s.objective - 1e-6 && upper - s.objective < 1e-2,
            "{upper} {}",
            s.objective
        );
        s.tunnel_opening[0][0]
    };
    // Between 2 m and 1 m, where R(105, 1 m) = 19.6875.
    let share = (15. - 8.5) / (19.6875 - 8.5);
    assert!((opening([2.5, 30., 40.]) - 0.5 * share).abs() < 1e-4);
    // Between 1 m and 0 m, where R(105, 1 m) = 14.6875.
    let share = (15. - 14.6875) / (30. - 14.6875);
    assert!((opening([2.5, 22., 40.]) - 0.5 * (1. + share)).abs() < 1e-4);
}

/// A shutter that stands shut, half open or open, and costs money to move. The
/// lake is worth more than its release, so the cheapest sufficient position wins.
#[test]
fn a_spillway_gate_can_have_listed_positions_and_a_cost() {
    let gate = |b: f64| TableCurve::new(vec![80., 100., 120.], vec![0., 10. * b, 30. * b]).unwrap();
    let element = Element::gate_with_rating(vec![0., 0.5, 1.], [0., 0.5, 1.].map(gate).to_vec());
    let mut c = outlet_case(
        vec![reservoir("Lake", 105., 1e6, 0.)],
        outlet("Lake", "Sea", element),
    );
    c.system.reservoirs[0].water_value = 0.001;
    let mut positions = Gate::positions([0., 0.5, 1.]);
    positions.history = History::steps(vec![-1., 0.], vec![0.]);
    positions.adjustment_cost = 4.;
    c.system.tunnels[0].gate = Some(positions);
    let least = Series::steps(vec![0., 0.5], vec![0., 5.]);
    c.limits
        .push(Limit::new("Least release", Quantity::flow("Reach")).min(least));
    let options = SolveOptions::default();
    let solved = Problem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            max_relative_gap: Some(1e-4),
            ..options.clone()
        })
        .unwrap()
        .reached(1e-4);
    let s = solved.schedule;
    assert_eq!(s.tunnel_opening[0], [0., 0.5]);
    // Half of 15 m³/s at 105 m for an hour, and half a movement.
    assert!((s.tunnel_flow[0][1] - 7.5).abs() < 1e-6);
    let expected = -0.001 * 7.5 * 3600. - 2.;
    assert!((s.objective - expected).abs() < 1e-3, "{}", s.objective);
    let upper = solved.bound.upper_bound;
    assert!(upper >= s.objective - 1e-6 && upper - s.objective < 0.01);

    // Counting open gates needs a shut state that is listed by itself.
    c.limits = vec![Limit::new("One open", Quantity::OpenGates(vec!["Outlet".into()])).max(1.)];
    assert!(Problem::new(&c).is_ok());
    c.system.tunnels[0].gate = Some(Gate::between(0., 1.));
    assert!(rejected(&c));
}

/// A lake feeds a junction through a tunnel, and water leaves the junction over
/// a crest. The level there settles where both carry the same flow.
#[test]
fn water_can_fall_into_a_river_from_a_pressure_junction() {
    let (fall, river) = outlet("Shaft", "Sea", crest(90.));
    let mut c = outlet_case(vec![reservoir("Lake", 105., 1e6, 1e-5)], (fall, river));
    c.system.tunnels.push(Tunnel::new(
        "Supply",
        "Lake",
        "Shaft",
        100.,
        Element::loss(0.05),
    ));
    let solved = Problem::new(&c)
        .unwrap()
        .solve(&with_gap(1e-3))
        .unwrap()
        .reached(1e-3);
    let s = solved.schedule;
    let passage = Passage::new(vec![crest(90.)]);
    for t in 0..2 {
        let (lake, shaft, q) = (s.head[0][t], s.head[1][t], s.tunnel_flow[0][t]);
        assert!(q > 1.);
        assert!((s.tunnel_flow[1][t] - q).abs() < 1e-6);
        assert!((lake - shaft - 0.05 * q * q).abs() < 1e-5);
        assert!((passage.free_discharge(1., shaft).unwrap() - q).abs() < 1e-5);
    }
}

/// The level of a junction above a crest lies between the crest and the lake.
#[test]
fn a_tunnel_and_a_crest_in_series_carry_the_same_flow() {
    let crest = Element::opening(90., Section::channel(0.5).unwrap());
    let mut c = outlet_case(
        vec![
            reservoir("Lake", 100., 1e6, 0.),
            reservoir("Lower", 20., 1e6, 0.),
        ],
        outlet("Hub", "Lower", crest),
    );
    c.system.tunnels.push(Tunnel::new(
        "Feeder",
        "Lake",
        "Hub",
        100.,
        Element::loss(0.5),
    ));
    let s = reconstruct(
        &c,
        &Controls {
            tunnel_opening: vec![vec![1.; 2]; 2],
            river_withdrawal: vec![vec![0.; 2]],
            ..Default::default()
        },
    );
    assert!(s.validation.feasible, "{:?}", s.validation);
    let q = s.tunnel_flow[1][0];
    // H_lake − H_hub = 0.5 Q², and Q = √(2g/3)·(2/3)·w·(H_hub − 90)^1.5.
    let hub = 100. - 0.5 * q * q;
    let released = (2f64 / 3.).powf(1.5) * 9.81f64.sqrt() * 0.5 * (hub - 90.).powf(1.5);
    assert!(q > 1. && (q - released).abs() < 1e-6, "{q} {released}");
    assert!((s.tunnel_flow[0][0] - q).abs() < 1e-8);
    assert!((s.river_release[0][0] - q).abs() < 1e-8);
}
