use openshop::*;
use std::collections::BTreeMap;
fn reservoir(name: &str, head: f64, volume: f64, slope: f64) -> Reservoir {
    Reservoir {
        name: name.into(),
        storage: Bounds::new(0., 2e6),
        initial_storage: volume,
        level: StorageCurve::Polynomial {
            reference_volume: volume,
            elevation: head,
            slope,
            curvature: 0.,
        },
        water_value: 0.,
        operation: Default::default(),
    }
}
fn river(source: &str, target: &str, law: RiverLaw) -> River {
    River {
        operation: Default::default(),
        name: "Reach".into(),
        source: source.into(),
        target: target.into(),
        law,
        gate: Bounds::new(0., 1.),
        capacity: 100.,
        transport: RiverTransport::Fixed { delay: 0. },
        allocation: 1.,
        inflow: 0.,
        water_value: 0.,
        history_grid: vec![],
        history_release: vec![],
        history_bernstein: vec![],
    }
}
fn case(reservoirs: Vec<Reservoir>, r: River) -> ScheduleCase {
    ScheduleCase {
        terminal_values: vec![],
        system: HydroSystem {
            reservoirs,
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.,
            }],
            rivers: vec![r],
            ..Default::default()
        },
        grid: vec![0., 0.5, 1.5],
        prices: vec![0.; 2],
        inflows: BTreeMap::new(),
        commitment: BTreeMap::new(),
        soft_constraints: vec![],
        reserve_groups: vec![],
        flow_requirements: vec![],
        transport_substeps: 1,
        operations: vec![],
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
    assert!(
        s.validation.feasible,
        "{:?}, status {:?}",
        s.validation, s.solver_status
    );
    s
}
fn gate(c: &mut ScheduleCase, values: Vec<f64>) {
    for attribute in [Attribute::GateMin, Attribute::GateMax] {
        c.operations.push(OperationalSeries {
            object: Object::River("Reach".into()),
            attribute,
            times: vec![0., 0.5],
            values: values.clone(),
        });
    }
}
#[test]
fn outlet_laws_match_heads_and_gate_schedules_without_losing_natural_inflow() {
    let laws = [
        RiverLaw::Controlled,
        RiverLaw::Orifice {
            coefficient: 2.,
            crest: 90.,
            allow_dry: false,
        },
        RiverLaw::Weir {
            coefficient: 0.1,
            crest: 90.,
            allow_dry: false,
        },
        RiverLaw::Level {
            curve: TableCurve::new(vec![80., 100., 120.], vec![1., 8., 12.]).unwrap(),
        },
    ];
    for law in laws {
        let weir = matches!(law, RiverLaw::Weir { .. });
        let mut c = case(
            vec![reservoir("Lake", 105., 1e6, 1e-5)],
            river("Lake", "Sea", law),
        );
        c.system.rivers[0].inflow = 3.;
        if !weir {
            gate(&mut c, vec![0., 0.6]);
        }
        let s = solve(&c);
        for t in 0..2 {
            let g = if weir { 1. } else { [0., 0.6][t] };
            let q = c.system.rivers[0]
                .law
                .outlet_flow(s.head[0][t], g, 100., 3.)
                .unwrap();
            assert!((s.river_withdrawal[0][t] - q).abs() < 1e-6);
            assert!((s.river_release[0][t] - q - 3.).abs() < 1e-6);
            assert!(
                (s.river_arrival_volume[0][t]
                    - 3600. * (c.grid[t + 1] - c.grid[t]) * s.river_release[0][t])
                    .abs()
                    < 1e-5
            );
            assert!(
                (s.storage[0][t + 1] - s.storage[0][t] + 3600. * (c.grid[t + 1] - c.grid[t]) * q)
                    .abs()
                    < 1e-4
            );
        }
    }
}
#[test]
fn dry_outlets_have_zero_discharge_without_singular_root_evaluation() {
    for law in [
        RiverLaw::Orifice {
            coefficient: 2.,
            crest: 120.,
            allow_dry: true,
        },
        RiverLaw::Weir {
            coefficient: 0.1,
            crest: 120.,
            allow_dry: true,
        },
    ] {
        let c = case(
            vec![reservoir("Lake", 100., 1e6, 1e-5)],
            river("Lake", "Sea", law),
        );
        let s = solve(&c);
        assert!(s.river_withdrawal[0].iter().all(|q| q.abs() < 1e-7));
    }
}
/// Inflow would lift the lake above its spillway crest. A cheap outlet can
/// release it, but only if the plan foresees the spill and the dispatch does
/// not mistake a falling level for negative spill.
#[test]
fn a_cheap_outlet_opens_before_the_lake_spills() {
    let rating = TableCurve::new(vec![80., 101., 102.], vec![0., 0., 60.]).unwrap();
    let mut spillway = river("Lake", "Sea", RiverLaw::Level { curve: rating });
    spillway.name = "Spillway".into();
    spillway.gate = Bounds::new(1., 1.);
    spillway.operation.flow_cost = 1000.;
    let mut bypass = river("Lake", "Sea", RiverLaw::Controlled);
    bypass.operation.flow_cost = 10.;
    let hours = 6;
    for volume in [1.8e6, 1.95e6] {
        // Level 100 m at 1.8 hm³, crest at 1.9 hm³, limit at 2 hm³.
        let mut lake = reservoir("Lake", 100., 1.8e6, 1e-5);
        lake.initial_storage = volume;
        let mut c = case(vec![lake], bypass.clone());
        c.system.rivers.push(spillway.clone());
        c.grid = (0..=hours).map(f64::from).collect();
        c.prices = vec![0.; hours as usize];
        c.inflows.insert("Lake".into(), vec![30.; hours as usize]);
        let s = solve(&c);
        // Released volumes in m³/s·h.
        let [bypassed, spilled] = [0, 1].map(|river| {
            let steps = s.grid.windows(2).zip(&s.river_withdrawal[river]);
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
            assert!(s.river_withdrawal[1].iter().all(|&q| q >= -1e-9));
            assert!(spilled < 0.2 * bypassed, "{spilled} {bypassed}");
        }
    }
}
/// A lake that starts half a metre above its crest releases 30 m³/s, whatever
/// the plan. An upper bound on income must charge for this spill.
#[test]
fn the_bound_charges_for_spill_forced_by_the_level() {
    let rating = TableCurve::new(vec![80., 101., 102.], vec![0., 0., 60.]).unwrap();
    let mut spillway = river("Lake", "Sea", RiverLaw::Level { curve: rating });
    spillway.gate = Bounds::new(1., 1.);
    spillway.operation.flow_cost = 1000.;
    // Level 101.5 m at 1.95 hm³, crest at 1.9 hm³.
    let mut c = case(vec![reservoir("Lake", 101.5, 1.95e6, 1e-5)], spillway);
    c.grid = vec![0., 1., 2.];
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let result = SchedulingProblem::new(&c)
        .unwrap()
        .solve_with_gap(&options, 0.1)
        .unwrap();
    let (bound, objective) = (result.bound.upper_bound, result.schedule.objective);
    assert!(objective < -5000., "{objective}");
    assert!(bound >= objective - 1e-6, "{bound} {objective}");
}
#[test]
fn channels_follow_signed_level_differences_and_conserve_water_in_both_directions() {
    for direction in [-1., 0., 1.] {
        for reference in [ReferenceLevel::Upstream, ReferenceLevel::Downstream] {
            let response = LevelFlowCurve::new(
                vec![80., 120.],
                vec![
                    TableCurve::new(vec![-20., 0., 20.], vec![-8., 0., 8.]).unwrap(),
                    TableCurve::new(vec![-20., 0., 20.], vec![-16., 0., 16.]).unwrap(),
                ],
            )
            .unwrap();
            let c = case(
                vec![
                    reservoir("A", 100. + 10. * direction, 1e6, 1e-5),
                    reservoir("B", 100., 1e6, 2e-5),
                ],
                river(
                    "A",
                    "B",
                    RiverLaw::Delta {
                        curve: response.clone(),
                        reference,
                    },
                ),
            );
            let s = solve(&c);
            for t in 0..2 {
                let (a, b) = (s.head[0][t], s.head[1][t]);
                let h = match reference {
                    ReferenceLevel::Upstream => a,
                    ReferenceLevel::Downstream => b,
                };
                assert!(
                    (s.river_withdrawal[0][t] - response.value(a - b, h).unwrap()).abs() < 1e-6
                );
                assert!((s.storage[0][t + 1] + s.storage[1][t + 1] - 2e6).abs() < 1e-4);
                assert!(s.river_storage[0][t].abs() < 1e-6);
                assert!(s.river_withdrawal[0][t] * direction >= -1e-7);
            }
        }
    }
}
#[test]
fn passive_channel_data_and_incompatible_operating_inputs_are_rejected() {
    assert!(
        LevelFlowCurve::new(
            vec![100.],
            vec![TableCurve::new(vec![-1., 0., 1.], vec![1., 0., 2.]).unwrap()]
        )
        .is_err()
    );
    let response = LevelFlowCurve::new(
        vec![100.],
        vec![TableCurve::new(vec![-1., 0., 1.], vec![-1., 0., 1.]).unwrap()],
    )
    .unwrap();
    let mut c = case(
        vec![
            reservoir("A", 100., 1e6, 1e-5),
            reservoir("B", 90., 1e6, 1e-5),
        ],
        river(
            "A",
            "B",
            RiverLaw::Delta {
                curve: response,
                reference: ReferenceLevel::Upstream,
            },
        ),
    );
    c.system.rivers[0].transport = RiverTransport::Fixed { delay: 0.1 };
    assert!(SchedulingProblem::new(&c).is_err());
    c.system.rivers[0].transport = RiverTransport::default();
    c.operations.push(OperationalSeries {
        object: Object::River("Reach".into()),
        attribute: Attribute::Inflow,
        times: vec![0.],
        values: vec![0.],
    });
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn minimum_release_includes_natural_water_before_reservoir_withdrawal() {
    let mut c = case(
        vec![reservoir("Lake", 100., 1e6, 0.)],
        river("Lake", "Sea", RiverLaw::Controlled),
    );
    c.system.reservoirs[0].water_value = 0.001;
    c.system.rivers[0].inflow = 1.;
    c.operations.push(OperationalSeries {
        object: Object::River("Reach".into()),
        attribute: Attribute::MinRelease,
        times: vec![0., 0.5],
        values: vec![2., 5.],
    });
    let s = solve(&c);
    assert!((s.river_release[0][0] - 2.).abs() < 1e-5);
    assert!((s.river_release[0][1] - 5.).abs() < 1e-5);
    assert!((s.river_withdrawal[0][0] - 1.).abs() < 1e-5);
    assert!((s.river_withdrawal[0][1] - 4.).abs() < 1e-5);

    // The compact relaxation determines the gate from net withdrawal.
    // No pressure model is needed, even with nonzero natural inflow.
    let result = SchedulingProblem::new(&c)
        .unwrap()
        .solve_with_gap(
            &SolveOptions {
                time_limit: 3.,
                ..Default::default()
            },
            1e-5,
        )
        .unwrap();
    assert!(result.bound.coupled_upper_bound.is_none());
    let gates = &result.schedule.river_opening[0];
    assert!((gates[0] - 1. / 99.).abs() < 1e-6);
    assert!((gates[1] - 4. / 99.).abs() < 1e-6);
}
#[test]
fn priced_release_deficits_trade_missing_volume_against_stored_water() {
    let mut c = case(
        vec![reservoir("Lake", 100., 1e6, 0.)],
        river("Lake", "Sea", RiverLaw::Controlled),
    );
    c.system.reservoirs[0].water_value = 0.001;
    c.system.rivers[0].inflow = 1.;
    let object = Object::River("Reach".into());
    c.operations.extend([
        OperationalSeries {
            object: object.clone(),
            attribute: Attribute::MinRelease,
            times: vec![0.],
            values: vec![3.],
        },
        OperationalSeries {
            object,
            attribute: Attribute::ReleasePenalty,
            times: vec![0., 0.5],
            values: vec![0.0001, 0.002],
        },
    ]);
    let schedule = solve(&c);
    assert!((schedule.river_release[0][0] - 1.).abs() < 1e-5);
    assert!((schedule.river_release[0][1] - 3.).abs() < 1e-5);
    assert!((schedule.release_shortfall_volume[0][0] - 3600.).abs() < 0.04);
    assert!(schedule.release_shortfall_volume[0][1] < 0.04);
    assert!((schedule.release_penalty_cost - 0.36).abs() < 1e-4);
    let expected = -0.36 - 0.001 * 2. * (c.grid[2] - c.grid[1]) * 3600.;
    assert!((schedule.objective - expected).abs() < 1e-4);
    let (fine, error) = SchedulingProblem::new(&c)
        .unwrap()
        .validate_replay(&schedule, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
    assert!((fine.release_penalty_cost - schedule.release_penalty_cost).abs() < 1e-8);
    c.operations[1].values[0] = -0.01;
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn a_river_junction_release_minimum_is_an_interval_average() {
    let mut c = case(
        vec![reservoir("Lake", 100., 1e6, 0.)],
        river("Lake", "Join", RiverLaw::Controlled),
    );
    c.grid = vec![0., 1., 2.];
    c.prices = vec![0.; 2];
    c.system.reservoirs[0].water_value = 0.001;
    c.system.rivers[0].name = "Upper".into();
    c.system.rivers[0].capacity = 10.;
    c.system.rivers[0].transport = RiverTransport::Fixed { delay: 0.5 };
    let mut lower = river("Join", "Sea", RiverLaw::Controlled);
    lower.name = "Lower".into();
    lower.capacity = 10.;
    c.system.rivers.push(lower);
    c.operations.push(OperationalSeries {
        object: Object::River("Lower".into()),
        attribute: Attribute::MinRelease,
        times: vec![0., 1.],
        values: vec![2., 0.],
    });
    let s = solve(&c);
    assert!((s.river_withdrawal[0][0] - 4.).abs() < 1e-5);
    assert!(s.river_withdrawal[0][1].abs() < 1e-5);
    assert!((s.river_release[1][0] - 2.).abs() < 1e-5);
    c.operations[0].values[0] = 11.;
    assert!(SchedulingProblem::new(&c).is_err());
}

/// Gate setting 0..0.5 raises the gate 0..0.5 m, 0.5..1 raises it to 2 m.
/// Ratings at 0, 1 and 2 m have different level knots and are not proportional.
fn gate_rating(middle: [f64; 3]) -> GateRating {
    GateRating::new(
        TableCurve::new(vec![0., 0.5, 1.], vec![0., 0.5, 2.]).unwrap(),
        vec![0., 1., 2.],
        vec![
            TableCurve::new(vec![100., 104., 110.], vec![0., 20., 80.]).unwrap(),
            TableCurve::new(vec![100., 108., 110.], middle.to_vec()).unwrap(),
            TableCurve::new(vec![100., 102., 106., 110.], vec![2., 4., 10., 30.]).unwrap(),
        ],
    )
    .unwrap()
}

#[test]
fn gate_ratings_reproduce_each_rated_height_and_interpolate_between_heights() {
    let r = gate_rating([1., 30., 40.]);
    // Settings 0 and 1 are the 0 m and 2 m ratings; 1 m is at setting 2/3.
    for (setting, rating) in [(0., 0), (2. / 3., 1), (1., 2)] {
        for level in [100., 101., 103., 105., 107., 109.5, 110.] {
            let expected = r.ratings()[rating].value(level).unwrap();
            assert!((r.value(level, setting).unwrap() - expected).abs() < 1e-9);
        }
    }
    // Setting 0.25 is 0.25 m: weight 0.25 on the 1 m rating.
    // R(105, 0 m) = 30, R(105, 1 m) = 1 + 29 * 5/8 = 19.125.
    assert!((r.value(105., 0.25).unwrap() - (0.75 * 30. + 0.25 * 19.125)).abs() < 1e-9);
    // Setting 0.75 is 1.25 m: weight 0.25 on the 2 m rating.
    // R(105, 2 m) = 8.5, R(103, 1 m) = 11.875, R(103, 2 m) = 5.5, R(101, 1 m) = 4.625, R(101, 2 m) = 3.
    assert!((r.value(105., 0.75).unwrap() - (0.75 * 19.125 + 0.25 * 8.5)).abs() < 1e-9);
    assert!((r.value(103., 0.75).unwrap() - (0.75 * 11.875 + 0.25 * 5.5)).abs() < 1e-9);
    assert!((r.value(101., 0.75).unwrap() - (0.75 * 4.625 + 0.25 * 3.)).abs() < 1e-9);
    assert!(r.value(111., 0.5).is_err() && r.value(105., 1.1).is_err());
}

#[test]
fn malformed_gate_ratings_are_rejected() {
    let curve = |x: Vec<f64>, y: Vec<f64>| TableCurve::new(x, y).unwrap();
    let ratings = || {
        vec![
            curve(vec![100., 110.], vec![0., 10.]),
            curve(vec![100., 110.], vec![0., 5.]),
        ]
    };
    // Setting heights beyond the rated heights would extrapolate.
    assert!(GateRating::new(curve(vec![0., 1.], vec![0., 3.]), vec![0., 2.], ratings()).is_err());
    // Settings must cover [0, 1].
    assert!(GateRating::new(curve(vec![0., 0.8], vec![0., 2.]), vec![0., 2.], ratings()).is_err());
    // Height must increase with setting.
    assert!(GateRating::new(curve(vec![0., 1.], vec![2., 0.]), vec![0., 2.], ratings()).is_err());
    // A rating must not decrease with level.
    let decreasing = vec![
        curve(vec![100., 110.], vec![10., 0.]),
        curve(vec![100., 110.], vec![0., 5.]),
    ];
    assert!(GateRating::new(curve(vec![0., 1.], vec![0., 2.]), vec![0., 2.], decreasing).is_err());
    // Unknown fields are rejected; a valid rating survives a JSON round trip.
    let law = RiverLaw::GatedLevel {
        rating: gate_rating([1., 30., 40.]),
    };
    let json = serde_json::to_string(&law).unwrap();
    let back: RiverLaw = serde_json::from_str(&json).unwrap();
    assert_eq!(serde_json::to_string(&back).unwrap(), json);
    assert!(
        serde_json::from_str::<RiverLaw>(&json.replace("\"ratings\"", "\"rating_curves\""))
            .is_err()
    );
    // Reservoir levels outside a rating are rejected for the river.
    let c = case(
        vec![reservoir("Lake", 112., 1e6, 0.)],
        river("Lake", "Sea", law),
    );
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn a_closed_gate_keeps_its_overflow_rating_and_water_moves_once_between_reservoirs() {
    let law = RiverLaw::GatedLevel {
        rating: gate_rating([1., 30., 40.]),
    };
    let mut c = case(
        vec![
            reservoir("Upper", 105., 1e6, 2e-6),
            reservoir("Lower", 90., 1e6, 1e-5),
        ],
        river("Upper", "Lower", law.clone()),
    );
    c.system.rivers[0].transport = RiverTransport::Fixed { delay: 0.75 };
    gate(&mut c, vec![1., 0.75]);
    let s = solve(&c);
    for t in 0..2 {
        let setting = [1., 0.75][t];
        let q = law.outlet_flow(s.head[0][t], setting, 100., 0.).unwrap();
        assert!((s.river_withdrawal[0][t] - q).abs() < 1e-6);
    }
    // The closed (2 m) gate still overflows: R(105, 2 m) = 8.5 m³/s.
    assert!(s.river_withdrawal[0][0] > 8.);
    let released = s.storage[0][0] - s.storage[0][2];
    let received = s.storage[1][2] - s.storage[1][0];
    let in_transit = *s.river_storage[0].last().unwrap();
    assert!(in_transit > 1.);
    assert!((released - received - in_transit).abs() < 1e-3);
    let withdrawn: f64 = (0..2)
        .map(|t| s.river_withdrawal[0][t] * 3600. * (c.grid[t + 1] - c.grid[t]))
        .sum();
    assert!((released - withdrawn).abs() < 1e-3);
    let (fine, error) = SchedulingProblem::new(&c)
        .unwrap()
        .validate_replay(&s, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
}

#[test]
fn the_optimized_gate_setting_follows_the_intermediate_rating() {
    // A valued lake must release 15 m³/s at a constant 105 m level. The lowest
    // release that meets it lies where R(105, Z(a)) = 15. The 0 m and 2 m
    // ratings are unchanged between the two cases.
    let setting = |middle: [f64; 3]| {
        let mut c = case(
            vec![reservoir("Lake", 105., 1e6, 0.)],
            river(
                "Lake",
                "Sea",
                RiverLaw::GatedLevel {
                    rating: gate_rating(middle),
                },
            ),
        );
        c.system.reservoirs[0].water_value = 0.001;
        c.operations.push(OperationalSeries {
            object: Object::River("Reach".into()),
            attribute: Attribute::MinRelease,
            times: vec![0.],
            values: vec![15.],
        });
        let s = solve(&c);
        let (fine, error) = SchedulingProblem::new(&c)
            .unwrap()
            .validate_replay(&s, &TimeAccuracy::default())
            .unwrap();
        assert!(fine.validation.feasible && error.converged());
        for t in 0..2 {
            assert!((s.river_release[0][t] - 15.).abs() < 1e-5);
        }
        // The objective bound reads the same rating family.
        let bounded = SchedulingProblem::new(&c)
            .unwrap()
            .solve_with_gap(
                &SolveOptions {
                    time_limit: 10.,
                    ..Default::default()
                },
                1e-4,
            )
            .unwrap();
        let upper = bounded.bound.upper_bound;
        assert!(
            upper >= s.objective - 1e-6 && upper - s.objective < 1e-2,
            "{upper} {}",
            s.objective
        );
        s.river_opening[0][0]
    };
    // R(105, 1 m) = 19.125: 15 = 19.125 - 10.625 w at 1 + w m, setting 0.5 + (0.5 + w) / 3.
    let w = 4.125 / 10.625;
    assert!((setting([1., 30., 40.]) - (0.5 + (0.5 + w) / 3.)).abs() < 1e-4);
    // R(105, 1 m) = 14.125: 15 = 30 - 15.875 z at z m, setting 0.5 + (z - 0.5) / 3.
    let z = 15. / 15.875;
    assert!((setting([1., 22., 40.]) - (0.5 + (z - 0.5) / 3.)).abs() < 1e-4);
}
