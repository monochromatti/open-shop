//! Passages: tunnels, gates, weirs and orifices under one conductance law.
use openshop::*;

const GRAVITY: f64 = 9.81;
const FLOOR: f64 = 100.;
const WIDTH: f64 = 5.;
const HEIGHT: f64 = 5.;
const STRICKLER: f64 = 35.;

fn section() -> Section {
    Section::rectangle(WIDTH, HEIGHT).unwrap()
}
fn reach(floor: f64, length: f64) -> Element {
    Element::reach(floor, section(), length, STRICKLER)
}
/// 2 km of tunnel with a gate after 800 m.
fn gated() -> Passage {
    Passage::new(vec![
        reach(FLOOR, 800.),
        Element::gate(FLOOR, section()),
        reach(FLOOR, 1200.),
    ])
}
/// Level `elevation + slope (V − 5e6)` in m for storage V in m³.
fn lake(name: &str, elevation: f64, slope: f64) -> Reservoir {
    Reservoir {
        inflow: Default::default(),
        name: name.into(),
        storage: Bounds::new(0., 1e7),
        initial_storage: 5e6,
        level: StorageCurve::Polynomial {
            reference_volume: 5e6,
            elevation,
            slope,
            curvature: 0.,
        },
        water_value: 0.,
        history: Default::default(),
    }
}
fn case(passage: Passage, a: Reservoir, b: Reservoir, hours: usize) -> ScheduleCase {
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![a, b],
            tunnels: vec![Tunnel::new("Link", "A", "B", 60., passage)],
            ..Default::default()
        },
        (0..=hours).map(|t| t as f64).collect(),
        vec![0.; hours],
    )
}
/// Let the gate follow the given positions.
fn replay(c: &mut ScheduleCase, openings: &[f64]) -> Schedule {
    c.system.tunnels[0].gate.get_or_insert_with(|| {
        let mut positions = openings.to_vec();
        positions.sort_by(f64::total_cmp);
        positions.dedup();
        Gate::positions(positions)
    });
    let others = c.system.tunnels.len() - 1;
    let controls = Controls {
        head_guess: None,
        reserve_capacity: None,
        commitment: vec![],
        unit_flow: vec![],
        river_withdrawal: vec![vec![0.; openings.len()]; c.system.rivers.len()],
        tunnel_opening: [
            vec![openings.to_vec()],
            vec![vec![1.; openings.len()]; others],
        ]
        .concat(),
    };
    let problem = SchedulingProblem::new(c).unwrap();
    let s = problem.reconstruct(&controls).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    s
}
fn close(value: f64, expected: f64, relative: f64) {
    assert!(
        (value - expected).abs() <= relative * expected.abs(),
        "{value} {expected}"
    );
}

#[test]
fn an_open_crest_is_a_weir() {
    let weir = |floor| Element::opening(floor, Section::channel(WIDTH).unwrap());
    let crest = Passage::new(vec![weir(FLOOR)]);
    // Critical flow: Q = (2/3)^(3/2) √g W d^(3/2), the coefficient 1.705.
    let free = |d: f64| (2f64 / 3.).powf(1.5) * GRAVITY.sqrt() * WIDTH * d.powf(1.5);
    for d in [0.2, 1., 3., 40.] {
        let q = crest.discharge(1., FLOOR + d, 90.).unwrap();
        close(q, free(d), 1e-3);
        assert_eq!(q, crest.discharge(1., FLOOR + d, FLOOR).unwrap());
        assert_eq!(-q, crest.discharge(1., 90., FLOOR + d).unwrap());
        // Villemonte (1947) for a crest drowned to a share r of the depth.
        for r in [0.3f64, 0.5, 0.7, 0.9, 0.95] {
            let drowned = free(d) * (1. - r.powf(1.5)).powf(0.385);
            close(
                crest.discharge(1., FLOOR + d, FLOOR + r * d).unwrap(),
                drowned,
                0.15,
            );
        }
    }
}

#[test]
fn a_gate_passes_from_weir_to_sluice_without_a_switch() {
    let gate = Passage::new(vec![Element::gate(FLOOR, section())]);
    let crest = Passage::new(vec![Element::opening(
        FLOOR,
        Section::channel(WIDTH).unwrap(),
    )]);
    let (opening, contraction) = (0.2, 0.61);
    let height = opening * HEIGHT;
    // The raised edge does not touch the water.
    let below = |p: &Passage, b| p.discharge(b, FLOOR + 0.9 * height, 90.).unwrap();
    close(below(&gate, opening), below(&crest, 1.), 1e-12);
    // Free jet of contracted height, and a drowned one.
    for supply in [1.5 * height, 3. * height, 10. * height] {
        let head = 2. * GRAVITY * (supply - contraction * height);
        let jet = contraction * height * WIDTH * head.sqrt();
        close(
            gate.discharge(opening, FLOOR + supply, 90.).unwrap(),
            jet,
            0.1,
        );
        let drowned = 2. / 3. * height * WIDTH * (2. * GRAVITY).sqrt();
        close(
            gate.discharge(opening, 110. + 1., 110.).unwrap(),
            drowned,
            1e-9,
        );
    }
    // No jump at the edge, and more water at every greater level and opening.
    let mut previous = 0.;
    for i in 1..=400 {
        let q = gate
            .discharge(opening, FLOOR + f64::from(i) / 100., 90.)
            .unwrap();
        assert!(q > previous && q - previous < 0.2);
        assert!(
            gate.discharge(0.3, FLOOR + f64::from(i) / 100., 90.)
                .unwrap()
                >= q - 1e-12
        );
        previous = q;
    }
    assert_eq!(gate.discharge(0., 110., 90.).unwrap(), 0.);
}

/// Supplying level for `q > 0` into `outlet`, by small steps in distance along
/// each reach and in level at the gate. The gate's edge is at `edge` m depth.
fn supply_level(outlet: f64, q: f64, lengths: [f64; 2], edge: f64) -> f64 {
    let friction = |h: f64| {
        let conveyance =
            |d: f64, perimeter: f64| STRICKLER * WIDTH * d * (WIDTH * d / perimeter).powf(2. / 3.);
        let full = conveyance(HEIGHT, 2. * (WIDTH + HEIGHT));
        let d = (h - FLOOR).min(HEIGHT);
        (q / conveyance(d, WIDTH + 2. * d).min(full)).powi(2)
    };
    let march = |mut h: f64, length: f64| {
        let n = 100_000;
        let dx = length / f64::from(n);
        for _ in 0..n {
            let middle = h + friction(h) * dx / 2.;
            h += friction(middle) * dx;
        }
        h
    };
    let after = march(outlet, lengths[1]);
    let conductance = |h: f64| 2. * GRAVITY * (2. / 3. * WIDTH * (h - FLOOR).min(edge)).powi(2);
    let (mut before, mut left) = (after, q * q);
    let dh = 1e-5;
    while left > conductance(before) * dh {
        left -= conductance(before + dh / 2.) * dh;
        before += dh;
    }
    march(before + left / conductance(before), lengths[0])
}

#[test]
fn flow_matches_the_integrated_water_surface_in_both_directions() {
    let forward = gated();
    let mut backward = gated();
    backward.elements.reverse();
    // Partly full, touching the roof, and submerged.
    for (outlet, q) in [(101., 6.), (103.5, 15.), (108., 30.)] {
        for opening in [0.2, 0.6, 1.] {
            let supply = supply_level(outlet, q, [800., 1200.], opening * HEIGHT);
            close(forward.discharge(opening, supply, outlet).unwrap(), q, 1e-3);
            close(
                backward.discharge(opening, outlet, supply).unwrap(),
                -q,
                1e-3,
            );
        }
    }
}

#[test]
fn a_full_passage_adds_its_resistances() {
    let mut c = case(gated(), lake("A", 112., 1e-6), lake("B", 107., 1e-6), 3);
    let s = replay(&mut c, &[1., 0.5, 0.2]);
    // Manning friction of the full 5 x 5 m section, and 1/(2g (2/3 b A)²).
    let friction = 2000. / (STRICKLER * 25. * (25f64 / 20.).powf(2. / 3.)).powi(2);
    let gate = |b: f64| 1. / (2. * GRAVITY * (2. / 3. * b * 25.).powi(2));
    let losses = [1., 0.5, 0.2].map(|b| friction + gate(b));
    // The same tunnel through known losses, and as the resistance law.
    let openings = vec![0.2, 0.5, 1.];
    let factors = openings.iter().map(|&b| gate(b)).collect();
    let known = Passage::new(vec![
        Element::loss(friction),
        Element::gate_with_loss(openings, factors).unwrap(),
    ]);
    let known = replay(
        &mut case(known, lake("A", 112., 1e-6), lake("B", 107., 1e-6), 3),
        &[1., 0.5, 0.2],
    );
    // The gate loses gate(1) / b², so the opening of a loss gate is b².
    let gated = Passage::new(vec![Element::loss(friction), Element::loss_gate(gate(1.))]);
    let gated = replay(
        &mut case(gated, lake("A", 112., 1e-6), lake("B", 107., 1e-6), 3),
        &[1., 0.25, 0.04],
    );
    let mut law = c.clone();
    law.system.tunnels[0] = Tunnel::new("Link", "A", "B", 60., Element::loss_gate(losses[0]));
    let law = replay(&mut law, &losses.map(|loss| losses[0] / loss));
    for (t, loss) in losses.into_iter().enumerate() {
        let q = s.tunnel_flow[0][t];
        close(q, ((s.head[0][t] - s.head[1][t]) / loss).sqrt(), 1e-8);
        close(known.tunnel_flow[0][t], q, 1e-8);
        close(gated.tunnel_flow[0][t], q, 1e-8);
        close(law.tunnel_flow[0][t], q, 1e-7);
    }
}

#[test]
fn a_reach_scales_to_a_known_full_loss() {
    let friction = 2000. / (STRICKLER * 25. * (25f64 / 20.).powf(2. / 3.)).powi(2);
    let rough = Passage::new(vec![reach(FLOOR, 2000.)]);
    let known = Passage::new(vec![Element::reach_with_loss(FLOOR, section(), friction)]);
    for (a, b) in [(101., 90.), (104., 102.), (110., 103.)] {
        close(
            known.discharge(1., a, b).unwrap(),
            rough.discharge(1., a, b).unwrap(),
            1e-12,
        );
    }
}

#[test]
fn a_circular_section_fills_like_a_circle() {
    // Orifice: Q = 2/3 A √(2 g Δh). Reach: R = L / (M A (D/4)^(2/3))².
    let circle = Section::circle(4.).unwrap();
    let area = std::f64::consts::PI * 4.;
    let orifice = Passage::new(vec![Element::opening(FLOOR, circle.clone())]);
    let q = orifice.discharge(1., 111., 110.).unwrap();
    close(q, 2. / 3. * area * (2. * GRAVITY).sqrt(), 1e-3);
    let tunnel = Passage::new(vec![Element::reach(FLOOR, circle, 1000., 60.)]);
    let q = tunnel.discharge(1., 111., 110.).unwrap();
    close(q, 60. * area / 1000f64.sqrt(), 1e-3);
}

#[test]
fn the_highest_floor_is_the_sill_and_levels_determine_one_downhill_flow() {
    for floors in [
        [100., 100., 100.],
        [102., 99., 98.],
        [98., 99.5, 102.],
        [97., 102., 96.],
    ] {
        let passage = Passage::new(vec![
            reach(floors[0], 800.),
            Element::gate(floors[1], section()),
            reach(floors[2], 1200.),
        ]);
        let sill = floors.into_iter().fold(0., f64::max);
        let levels = [
            90., 97.5, 100., 101., 102., 102.001, 102.5, 104., 107., 112.,
        ];
        for opening in [0.05, 0.4, 1.] {
            for a in levels {
                let mut previous = f64::INFINITY;
                for b in levels {
                    let q = passage.discharge(opening, a, b).unwrap();
                    let drop = a.max(sill) - b.max(sill);
                    assert!(q * drop >= 0. && (q == 0.) == (drop == 0.), "{a} {b} {q}");
                    // A higher receiving level never increases the flow.
                    assert!(q <= previous + 1e-9);
                    previous = q;
                    let back = passage.discharge(opening, b, a).unwrap();
                    assert!(drop != 0. || back == 0.);
                }
            }
        }
    }
}

#[test]
fn a_shallow_reservoir_drains_to_the_sill_and_refills_when_the_deep_one_rises() {
    // Shallow (A) falls from 103 m; deep (B) starts at 96 m, below the sill,
    // and rises above it on a large inflow. Both change by 1 m per 1e5 m³.
    let hours = 48;
    let mut c = case(gated(), lake("A", 103., 1e-5), lake("B", 96., 1e-5), hours);
    let mut inflow = vec![0.; hours];
    inflow[30..40].fill(25.);
    crate::set_inflow(&mut c, "B", inflow);
    let s = replay(&mut c, &vec![1.; hours]);
    let q = &s.tunnel_flow[0];
    assert!(q[0] > 5. && q[..29].windows(2).all(|w| w[1] < w[0]));
    assert!(q[29] < 0.1 * q[0]);
    // One hourly step of the drainage may end slightly below the sill.
    assert!(s.head[0].iter().all(|h| *h > FLOOR - 1e-3));
    assert!(q[39] < -5., "the deep reservoir refills the shallow one");
    let moved: f64 = q.iter().map(|q| q * 3600.).sum();
    let supplied = 10. * 25. * 3600.;
    assert!((s.storage[0][hours] - (5e6 - moved)).abs() < 1e-2);
    assert!((s.storage[1][hours] - (5e6 + moved + supplied)).abs() < 1e-2);
}

#[test]
fn levels_below_the_sill_exchange_no_water() {
    let mut c = case(gated(), lake("A", 99., 1e-6), lake("B", 95., 1e-6), 2);
    let s = replay(&mut c, &[1., 0.5]);
    assert_eq!(s.tunnel_flow[0], vec![0., 0.]);
}

#[test]
fn reconstructed_shallow_flow_obeys_the_law() {
    for depth in [0.05, 0.3, 1.] {
        let mut c = case(
            gated(),
            lake("A", FLOOR + depth, 1e-6),
            lake("B", 95., 1e-6),
            2,
        );
        let s = replay(&mut c, &[1., 0.3]);
        for (t, b) in [1., 0.3].into_iter().enumerate() {
            let law = gated().discharge(b, s.head[0][t], s.head[1][t]).unwrap();
            assert!(
                (s.tunnel_flow[0][t] - law).abs() < 1e-4 * law,
                "{depth} {law}"
            );
        }
    }
}

#[test]
fn closed_listed_and_continuous_gate_positions_are_replayed() {
    let mut c = case(gated(), lake("A", 104., 1e-6), lake("B", 101., 1e-6), 4);
    c.system.tunnels[0].gate = Some(Gate::between(0.05, 1.).or_shut());
    let s = replay(&mut c, &[1., 0.3, 0.1, 0.]);
    let q = &s.tunnel_flow[0];
    assert!(q[0] > q[1] && q[1] > q[2] && q[2] > 0.);
    assert_eq!(q[3], 0.);
    assert!(s.head[0][3] > s.head[1][3] + 2.);
    c.system.tunnels[0].gate = Some(Gate::positions([0., 1.]));
    let s = replay(&mut c, &[1., 0., 1., 0.]);
    assert!(s.tunnel_flow[0][2] > 0. && s.tunnel_flow[0][3] == 0.);
}

#[test]
fn a_pressure_junction_divides_water_from_a_partly_full_passage() {
    // A supplies the hub, which feeds B and C through full tunnels of loss
    // factors 0.02 and 0.08.
    let mut c = case(gated(), lake("A", 104., 0.), lake("B", 90., 0.), 1);
    c.system.reservoirs.push(lake("C", 90., 0.));
    c.system.tunnels[0].target = "Hub".into();
    c.system.tunnels.extend([
        Tunnel::new("To B", "Hub", "B", 60., Element::loss(0.02)),
        Tunnel::new("To C", "Hub", "C", 60., Element::loss(0.08)),
    ]);
    let s = replay(&mut c, &[1.]);
    let [q, b, d] = [0, 1, 2].map(|e| s.tunnel_flow[e][0]);
    assert!((q - b - d).abs() < 1e-6 && (b - 2. * d).abs() < 1e-6);
    let hub = 90. + 0.02 * b * b;
    close(gated().discharge(1., 104., hub).unwrap(), q, 1e-6);
}

#[test]
fn replay_converges_in_time_through_the_transition() {
    let mut c = case(gated(), lake("A", 106., 2e-6), lake("B", 98., 2e-6), 24);
    let s = replay(&mut c, &[1.; 24]);
    assert!(s.head[0][0] > FLOOR + HEIGHT && s.head[0][23] < FLOOR + HEIGHT);
    let (fine, error) = SchedulingProblem::new(&c)
        .unwrap()
        .validate_replay(&s, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
}

#[test]
fn a_measured_gate_interpolates_its_wetted_area() {
    // √G grows by 10 per metre above 100 m when open, and half that at 0.5.
    let curve = |root: f64| {
        TableCurve::new(vec![99., 100., 102.], vec![0., 0., (2. * root).powi(2)]).unwrap()
    };
    let gate = Passage::new(vec![Element::Measured {
        openings: vec![0.5, 1.],
        conductance: vec![curve(5.), curve(10.)],
    }]);
    // ∫ (k d)² dd to depth 2 m, then the constant (2 k)² for 1 m.
    for (opening, k) in [(0.5, 5.), (0.75, 7.5), (1., 10.)] {
        let expected = k * (8f64 / 3. + 4.).sqrt();
        close(gate.discharge(opening, 103., 95.).unwrap(), expected, 1e-4);
        assert_eq!(gate.discharge(opening, 100., 99.5).unwrap(), 0.);
    }
    assert!(gate.discharge(0.4, 103., 95.).is_err());
}

#[test]
fn input_is_checked_and_survives_a_json_round_trip() {
    let c = case(gated(), lake("A", 104., 0.), lake("B", 101., 0.), 1);
    let json = serde_json::to_string(&c).unwrap();
    let read: ScheduleCase = serde_json::from_str(&json).unwrap();
    assert_eq!(read.system.tunnels, c.system.tunnels);
    let documented: Passage = serde_json::from_str(
        r#"[
          {"kind": "reach", "floor": 100, "section": {"width": {"x": [0, 5], "y": [5, 5]}},
           "friction": {"strickler": {"length": 800, "coefficient": 35}}},
          {"kind": "opening", "floor": 100, "section": {"width": {"x": [0, 5], "y": [5, 5]}},
           "movable": true},
          {"kind": "reach", "floor": 100, "section": {"width": {"x": [0, 5], "y": [5, 5]}},
           "friction": {"strickler": {"length": 1200, "coefficient": 35}}}
        ]"#,
    )
    .unwrap();
    assert_eq!(documented, gated());
    let accepted = |edit: &dyn Fn(&mut Tunnel)| {
        let mut c = c.clone();
        edit(&mut c.system.tunnels[0]);
        SchedulingProblem::new(&c).is_ok()
    };
    let through = |e: Vec<Element>| accepted(&|t| t.passage = Passage::new(e.clone()));
    let gate = || Element::gate(FLOOR, section());
    let channel = || Section::channel(5.).unwrap();
    assert!(accepted(&|t| t.gate = Some(Gate::fixed(0.3))));
    assert!(!through(vec![Element::loss(0.)]));
    assert!(accepted(&|t| t.passage = Element::loss_gate(1e-3).into()));
    assert!(!through(vec![
        Element::gate_with_loss(vec![0., 1.], vec![1., 2.]).unwrap()
    ]));
    assert!(!through(vec![]));
    assert!(!through(vec![gate(), gate()]));
    assert!(!through(vec![reach(FLOOR, 0.)]));
    assert!(!through(vec![reach(f64::NAN, 1.)]));
    assert!(!through(vec![Element::gate(FLOOR, channel())]));
    assert!(!through(vec![Element::reach_with_loss(
        FLOOR,
        channel(),
        1.
    )]));
    // Any passage can be shut, but only a gate element throttles it.
    let plain = Passage::new(vec![reach(FLOOR, 100.)]);
    for (opening, valid) in [(0., true), (0.5, false), (1., true)] {
        let set = accepted(&|t| {
            t.passage = plain.clone();
            t.gate = Some(Gate::fixed(opening));
        });
        assert_eq!(set, valid);
    }
    let falling = TableCurve::new(vec![100., 101.], vec![2., 1.]).unwrap();
    assert!(!through(vec![Element::Measured {
        openings: vec![1.],
        conductance: vec![falling],
    }]));
}

#[test]
fn a_partly_open_passage_supplies_a_pressure_junction() {
    // Lake B holds the hub near its own level, above and below the sill.
    let mut c = case(gated(), lake("A", 104., 1e-6), lake("B", 101., 1e-6), 1);
    c.system.tunnels[0].target = "Hub".into();
    c.system.tunnels[0].gate = Some(Gate::between(0.05, 1.));
    for (level, loss) in [(99., 1e-3), (101., 1e-3), (103., 0.05), (103., 1e-4)] {
        c.system.reservoirs[1] = lake("B", level, 1e-6);
        c.system.tunnels.truncate(1);
        c.system
            .tunnels
            .push(Tunnel::new("To B", "Hub", "B", 60., Element::loss(loss)));
        for opening in [0.05, 0.3, 1.] {
            let s = replay(&mut c, &[opening]);
            let q = s.tunnel_flow[0][0];
            let hub = s.head[1][0] + loss * q * q;
            close(
                gated().discharge(opening, s.head[0][0], hub).unwrap(),
                q,
                1e-6,
            );
        }
    }
}

/// One plan per gate position, and discharge `flow` of a unit that always runs.
fn plan(c: &ScheduleCase, openings: &[f64], flow: f64) -> Controls {
    let n = c.grid.len() - 1;
    let units = c.system.units.len();
    let others = c.system.tunnels.len() - 1;
    Controls {
        head_guess: None,
        reserve_capacity: None,
        commitment: vec![vec![true; n]; units],
        unit_flow: vec![vec![flow; n]; units],
        river_withdrawal: vec![],
        tunnel_opening: [vec![openings.to_vec()], vec![vec![1.; n]; others]].concat(),
    }
}
/// The case with a continuous gate and a station from lake B to the sea.
fn station(passage: Passage, a: Reservoir, b: Reservoir, hours: usize) -> ScheduleCase {
    let mut c = case(passage, a, b, hours);
    c.system.tunnels[0].gate = Some(Gate::between(0.05, 1.));
    c.system.boundaries.push(Boundary {
        name: "Sea".into(),
        head: 20.0.into(),
    });
    c.system.plants.push(Plant::new("Station", "B", "Sea"));
    c.system.units.push(Unit::new(
        "Unit",
        "Station",
        Bounds::new(3., 60.),
        Bounds::new(0.5, 80.),
        Bounds::new(40., 110.),
        Efficiency::constant(0.9),
    ));
    let hour = |t: usize| std::f64::consts::TAU * t as f64 / 24.;
    c.prices = Series::on_grid(
        &c.grid,
        (0..hours).map(|t| 50. + 20. * hour(t).sin()).collect(),
    );
    c
}
fn refine(c: &ScheduleCase, opening: f64, flow: f64) -> Schedule {
    let controls = plan(c, &vec![opening; c.grid.len() - 1], flow);
    let s = SchedulingProblem::new(c)
        .unwrap()
        .refine(&controls, &SolveOptions::default())
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.time_error.as_ref().unwrap().converged());
    // The flows obey the law, computed apart from the schedule.
    let passage = &c.system.tunnels[0].passage;
    if c.system.junctions().is_empty() {
        for (t, q) in s.tunnel_flow[0].iter().enumerate() {
            let (a, b, opening) = (s.head[0][t], s.head[1][t], s.tunnel_opening[0][t]);
            let law = passage.discharge(opening, a, b).unwrap();
            assert!((q - law).abs() < 1e-3 * law.abs() + 1e-3, "{q} {law}");
        }
    }
    s
}

#[test]
fn dispatch_lowers_a_gate_that_hangs_clear_of_the_water() {
    // Water is worth more in A. The flow is 3 m deep under an edge at 5 m,
    // where a small movement of the gate changes nothing.
    let valued = |mut lake: Reservoir, value| {
        lake.water_value = value;
        lake
    };
    let (a, b) = (lake("A", 103., 1e-5), lake("B", 96., 1e-6));
    let mut c = case(gated(), valued(a.clone(), 0.02), valued(b.clone(), 0.01), 6);
    c.system.tunnels[0].gate = Some(Gate::between(0.05, 1.));
    let s = refine(&c, 1., 0.);
    assert!(s.tunnel_opening[0].iter().all(|b| *b < 0.0501));

    // Water is worth more in B, but A may give only part of it: the gate has
    // to throttle, and every start finds the full allowance.
    let mut c = case(gated(), a, valued(b, 0.01), 6);
    c.system.tunnels[0].gate = Some(Gate::between(0.05, 1.));
    let allowance = 1.1e5;
    c.system.reservoirs[0].storage.min = 5e6 - allowance;
    for start in [1., 0.6, 0.05] {
        close(refine(&c, start, 0.).objective, 0.01 * allowance, 1e-6);
    }
}

#[test]
fn dispatch_finds_the_best_of_all_gate_positions() {
    // Two hours at a fixed station discharge. A may give only part of its
    // water, and early water raises the head of lake B for longer.
    let mut c = station(gated(), lake("A", 104., 4e-6), lake("B", 98., 4e-5), 2);
    c.system.units[0].flow = Bounds::new(20., 20.);
    c.system.reservoirs[0].storage.min = 5e6 - 8e4;
    c.system.reservoirs[1].water_value = 1e-4;
    let problem = SchedulingProblem::new(&c).unwrap();
    let mut best = f64::NEG_INFINITY;
    let position = |i: usize| 0.05 + 0.95 * (i as f64 / 60.).powi(2);
    for i in 0..=60 {
        for j in 0..=60 {
            let controls = plan(&c, &[position(i), position(j)], 20.);
            let s = problem.reconstruct(&controls).unwrap();
            if s.validation.feasible {
                best = best.max(s.objective);
            }
        }
    }
    for start in [1., 0.1] {
        let s = refine(&c, start, 20.);
        // On the same hourly steps the scan cannot beat the dispatch.
        let controls = s.controls().unwrap();
        let hourly = problem.reconstruct(&controls).unwrap().objective;
        assert!(hourly >= best - 1e-6 * best, "{hourly} {best}");
        assert!(hourly <= best + 1e-3 * best, "{hourly} {best}");
    }
}

#[test]
fn a_full_passage_earns_what_its_resistance_earns() {
    // A tunnel that loses R/b Q², stated as half of R and a gate with the rest.
    let hours = 48;
    let resistance = 4e-3;
    let openings: Vec<f64> = (1..=100).map(|i| (f64::from(i) / 100.).powi(2)).collect();
    let rest = openings.iter().map(|b| resistance / b - resistance / 2.);
    let factors = rest.collect();
    let mut c = station(
        Passage::new(vec![
            Element::loss(resistance / 2.),
            Element::gate_with_loss(openings, factors).unwrap(),
        ]),
        valued(lake("A", 125., 1e-6), 0.0086),
        valued(lake("B", 118., 5e-7), 0.0085),
        hours,
    );
    crate::set_inflow(&mut c, "A", vec![12.; hours]);
    let mut law = c.clone();
    law.system.tunnels[0].passage = Element::loss_gate(resistance).into();
    let expected = refine(&law, 1., 40.).objective;
    for start in [1., 0.3] {
        close(refine(&c, start, 40.).objective, expected, 1e-5);
    }
}

#[test]
fn dispatch_passes_through_dry_filling_and_reversing_passages() {
    let hours = 24;
    let c = |a: f64, b: f64, slope: f64, inflow: [f64; 2]| {
        let mut c = station(gated(), lake("A", a, slope), lake("B", b, 5e-7), hours);
        c.system.reservoirs[0].water_value = 0.0095;
        c.system.reservoirs[1].water_value = 0.0085;
        for (name, q) in ["A", "B"].into_iter().zip(inflow) {
            let half = [vec![q; hours / 2], vec![0.; hours / 2]];
            crate::set_inflow(&mut c, name, half.concat());
        }
        c
    };
    let incomes = |c: &ScheduleCase, flows: [bool; 2]| {
        [1., 0.3].map(|start| {
            let s = refine(c, start, 15.);
            let q = &s.tunnel_flow[0];
            let directions = [q.iter().any(|q| *q > 1.), q.iter().any(|q| *q < -1.)];
            assert_eq!(directions, flows);
            s.objective
        })
    };
    // Below the sill for good: the passage earns what a shut one earns.
    let dry = c(98., 95., 1e-7, [0., 5.]);
    let mut shut = dry.clone();
    shut.system.tunnels[0].gate = Some(Gate::fixed(0.));
    let shut = refine(&shut, 0., 15.).objective;
    for income in incomes(&dry, [false; 2]) {
        close(income, shut, 1e-8);
    }
    // Lake A starts below the sill, rises above it and drains to it again.
    let mut fills = c(99.5, 95., 1e-5, [12., 0.]);
    fills.system.reservoirs[0].water_value = 0.;
    let [open, throttled] = incomes(&fills, [true, false]);
    close(open, throttled, 1e-6);
    // Lake B fills lake A until their levels meet.
    let [open, throttled] = incomes(&c(99., 103., 1e-6, [0., 30.]), [false, true]);
    close(open, throttled, 1e-3);
}

#[test]
fn dispatch_supplies_a_station_at_a_junction() {
    let hours = 24;
    let mut c = station(gated(), lake("A", 104., 1e-6), lake("B", 101., 5e-7), hours);
    c.system.reservoirs[0].water_value = 0.0095;
    c.system.reservoirs[1].water_value = 0.0085;
    c.system.tunnels[0].target = "Hub".into();
    c.system
        .tunnels
        .push(Tunnel::new("From B", "B", "Hub", 80., Element::loss(1e-3)));
    c.system.plants[0].source = "Hub".into();
    let incomes = [1., 0.3].map(|start| refine(&c, start, 15.).objective);
    close(incomes[0], incomes[1], 1e-5);
}

/// Solve the case and bound the result on its own steps.
fn solve(c: &ScheduleCase) -> (Schedule, ObjectiveBound) {
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(c).unwrap();
    let s = problem.solve(&options).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!(s.time_error.as_ref().unwrap().converged());
    let bound = problem.objective_bound(&s, BoundScope::Case, 5.).unwrap();
    assert!(bound.upper_bound >= s.objective, "{bound:?}");
    (s, bound)
}
fn valued(mut lake: Reservoir, value: f64) -> Reservoir {
    lake.water_value = value;
    lake
}

#[test]
fn the_search_and_its_bound_agree_on_partly_full_passages() {
    // Water is worth more in B, equal, and more in A. The last passage fills.
    for (a, b, value) in [
        (104., 101., 0.007),
        (104., 101., 0.0085),
        (104., 101., 0.0095),
        (106., 104., 0.0084),
    ] {
        let c = station(
            gated(),
            valued(lake("A", a, 1e-6), value),
            valued(lake("B", b, 5e-7), 0.0085),
            12,
        );
        let (s, bound) = solve(&c);
        assert!(bound.relative_gap < 2e-3, "{bound:?}");
        // Dispatch of plans that run throughout.
        for opening in [1., 0.3] {
            let other = refine(&c, opening, 20.);
            assert!(s.objective >= other.objective * (1. - 1e-3));
            assert!(bound.upper_bound >= other.objective * (1. - 1e-4));
        }
    }
}

#[test]
fn a_full_passage_is_bounded_like_its_resistance() {
    let friction = |length: f64| {
        let radius = WIDTH * HEIGHT / (2. * (WIDTH + HEIGHT));
        length / (STRICKLER * WIDTH * HEIGHT * radius.powf(2. / 3.)).powi(2)
    };
    let passage = Passage::new(vec![reach(FLOOR, 2000.)]);
    let mut c = station(
        passage,
        valued(lake("A", 125., 1e-6), 0.0086),
        valued(lake("B", 120., 5e-7), 0.0085),
        12,
    );
    c.system.tunnels[0].gate = None;
    let (s, bound) = solve(&c);
    c.system.tunnels[0] = Tunnel::new("Link", "A", "B", 60., Element::loss(friction(2000.)));
    let (submerged, limit) = solve(&c);
    close(s.objective, submerged.objective, 1e-4);
    close(bound.upper_bound, limit.upper_bound, 1e-3);
}

#[test]
fn the_search_finds_the_best_of_all_gate_plans() {
    // Prescribed discharge at the station, so that a plan is a list of gate
    // positions. The passage is dry, partly full or full, and may reverse.
    for (a, b, value) in [
        (102., 99., 0.),
        (100.5, 101.5, 0.01),
        (107., 104., 0.004),
        (99.5, 102., 0.006),
    ] {
        let (a, b) = (lake("A", a, 2e-6), lake("B", b, 2e-6));
        let mut c = station(gated(), valued(a, value), valued(b, 0.005), 4);
        let mut gate = Gate::positions([0., 0.4, 1.]);
        gate.history = History::steps(vec![-1., 0.], vec![1.]);
        gate.adjustment_cost = 3.;
        c.system.tunnels[0].gate = Some(gate);
        c.system.units[0].flow = Bounds::new(20., 20.001);
        crate::free_units(&mut c);
        crate::prescribe(&mut c, "Unit", vec![true; 4]);
        let (s, bound) = solve(&c);
        let problem = SchedulingProblem::new(&c).unwrap();
        let mut best = f64::NEG_INFINITY;
        for k in 0..81 {
            let openings = [1, 3, 9, 27].map(|d| [0., 0.4, 1.][k / d % 3]);
            let other = problem.reconstruct(&plan(&c, &openings, 20.)).unwrap();
            if other.validation.feasible {
                best = best.max(other.objective);
            }
        }
        // The plans above are replayed on whole hours.
        let accuracy = 2e-3 * best.abs();
        assert!(s.objective >= best - accuracy, "{} {best}", s.objective);
        assert!(bound.upper_bound >= best - accuracy, "{bound:?} {best}");
        if s.grid == c.grid {
            assert!(bound.upper_bound >= best * (1. - 1e-6), "{bound:?} {best}");
        }
        assert!(bound.relative_gap < 0.02, "{bound:?}");
    }
}

#[test]
fn a_station_behind_a_partly_full_passage_is_searched_and_bounded() {
    let mut c = station(
        gated(),
        valued(lake("A", 104., 1e-6), 0.007),
        valued(lake("B", 103., 5e-7), 0.0085),
        6,
    );
    c.system.tunnels[0].target = "Hub".into();
    c.system
        .tunnels
        .push(Tunnel::new("Pipe", "B", "Hub", 60., Element::loss(1e-4)));
    c.system.plants[0].source = "Hub".into();
    let (s, bound) = solve(&c);
    let other = refine(&c, 1., 20.);
    assert!(s.objective >= other.objective * (1. - 1e-3));
    assert!(bound.relative_gap < 0.03, "{bound:?}");
}

/// The marginal value of inflow into each lake and hour equals the difference
/// between the incomes with 100 m³ more and less.
fn check_inflow_values(c: &ScheduleCase) -> Schedule {
    let solve = |c: &ScheduleCase| {
        let options = SolveOptions {
            tolerance: 1e-9,
            ..Default::default()
        };
        let s = SchedulingProblem::new(c).unwrap().solve(&options).unwrap();
        assert!(s.validation.feasible, "{:?}", s.validation);
        s
    };
    let s = solve(c);
    let options = SolveOptions {
        tolerance: 1e-7,
        ..Default::default()
    };
    let problem = SchedulingProblem::new(c).unwrap();
    let values = problem.inflow_values(&s, &options).unwrap();
    for (name, prices) in ["A", "B"].into_iter().zip(values.prices().unwrap()) {
        for (t, &price) in prices.iter().enumerate() {
            let income = |volume: f64| {
                let mut c = c.clone();
                crate::add_inflow(&mut c, name, t, volume / 3600.);
                solve(&c).objective
            };
            // Income is not quadratic in the volume where a dry passage fills.
            close(price, (income(100.) - income(-100.)) / 200., 2e-5);
        }
    }
    s
}
/// Two lakes of about 1 km² with a station that always runs.
fn valued_station(passage: Passage, a: f64, b: f64) -> ScheduleCase {
    let lakes = [("A", a, 0.008), ("B", b, 0.0095)]
        .map(|(name, level, value)| valued(lake(name, level, 1e-5), value));
    let [a, b] = lakes;
    let mut c = station(passage, a, b, 3);
    crate::prescribe(&mut c, "Unit", vec![true; 3]);
    crate::set_inflow(&mut c, "A", vec![12.; 3]);
    crate::set_inflow(&mut c, "B", vec![2.; 3]);
    c.system.units[0].efficiency = Efficiency::Quadratic {
        peak: 0.92,
        best_flow: 25.,
        flow_curvature: 3e-4,
        best_head: 0.,
        head_curvature: 0.,
    };
    c
}

#[test]
fn inflow_values_follow_the_water_through_a_passage() {
    let fixed = |level: f64, opening: f64| {
        let mut c = valued_station(gated(), level, level - 2.);
        c.system.tunnels[0].gate = Some(Gate::fixed(opening));
        c
    };
    check_inflow_values(&fixed(103., 0.3));
    // Lake A starts below the sill and rises above it.
    let filling = check_inflow_values(&fixed(99.5, 1.));
    assert_eq!(filling.tunnel_flow[0][0], 0.);
    assert!(filling.tunnel_flow[0][2] > 0.1);
    // A free gate hangs clear of the water, then holds it back.
    let mut free = valued_station(gated(), 103., 101.);
    free.system.reservoirs[0].water_value = 0.0096;
    let opening = check_inflow_values(&free).tunnel_opening[0].clone();
    assert!(opening[0] > 0.9 && opening[2] < 0.1, "{opening:?}");
}

#[test]
fn an_outfall_through_an_inlet_crest_moves_water_once_through_a_river() {
    // Free flow over a crest at 99 m that passes 2 m³/s at a depth of 1 m.
    let width = 2. / ((2f64 / 3.).powf(1.5) * GRAVITY.sqrt());
    let crest = Element::opening(99., Section::channel(width).unwrap());
    let passage = Passage::new(vec![crest, Element::loss(5.)]);
    let mut c = case(passage, lake("A", 100., 0.), lake("B", 20., 0.), 3);
    c.system.boundaries.push(Boundary {
        name: "Tail".into(),
        head: 20.0.into(),
    });
    c.system.tunnels[0].target = "Tail".into();
    c.system.tunnels[0].discharge_river = Some("Reach".into());
    c.system.rivers.push(River {
        minimum_flow: 0.,
        switching: Default::default(),
        name: "Reach".into(),
        source: "Outfall".into(),
        target: "B".into(),
        capacity: 20.,
        transport: RiverTransport::Fixed { delay: 0.5 },
        allocation: 1.,
        inflow: 0.0.into(),
        water_value: 0.,
        history: Default::default(),
    });
    let s = replay(&mut c, &[1.; 3]);
    s.tunnel_flow[0].iter().for_each(|&q| close(q, 2., 1e-5));
    let released = 5e6 - s.storage[0][3];
    let received = s.storage[1][3] - 5e6;
    close(released, 3. * 3600. * 2., 1e-5);
    assert!((released - received - s.river_storage[0].last().unwrap()).abs() < 1e-6);
}

#[test]
fn flow_over_a_crest_is_bounded_by_its_passage() {
    // The tunnel may carry 20 m³/s. The fall of A above the dry crest at 80 m
    // drives about 2 m³/s, and an inlet crest 0.6 m wide with 1 m of water
    // admits 1 m³/s.
    let lake = |name: &str, level: f64, value: f64| Reservoir {
        water_value: value,
        ..lake(name, level, 1e-7)
    };
    let crest = |floor, width| Element::opening(floor, Section::channel(width).unwrap());
    let options = SolveOptions {
        time_limit: 10.,
        ..Default::default()
    };
    for inlet in [None, Some(crest(99., 0.6))] {
        let elements = [inlet, Some(Element::loss(5.)), Some(crest(80., 60.))];
        let passage = Passage::new(elements.into_iter().flatten().collect());
        let mut c = case(passage, lake("A", 100., 0.), lake("B", 20., 0.01), 60);
        c.system.tunnels[0].capacity = 20.;
        let mut problem = SchedulingProblem::new(&c).unwrap();
        let result = problem.solve_with_gap(&options, 0.01);
        assert!(result.is_ok(), "{:?}", result.err());
    }
}

#[test]
fn the_bound_of_a_gated_passage_closes_to_a_hundredth_of_a_percent() {
    // B values water more, so the gate opens and the inlet limits the flow.
    let lake = |name: &str, level: f64, slope: f64, value: f64| Reservoir {
        water_value: value,
        ..lake(name, level, slope)
    };
    let crest = |floor| Element::opening(floor, Section::channel(0.586).unwrap());
    let passage = Passage::new(vec![crest(98.), Element::loss(5.), crest(40.)]);
    let (a, b) = (lake("A", 100., 1e-5, 0.001), lake("B", 20., 0., 0.01));
    let mut c = case(passage, a, b, 2);
    c.system.tunnels[0].gate = Some(Gate::positions(vec![0., 1.]));
    let mut problem = SchedulingProblem::new(&c).unwrap();
    let solution = problem.solve_with_gap(&SolveOptions::default(), 1e-4);
    let solution = solution.unwrap();
    assert_eq!(solution.schedule.tunnel_opening[0], [1., 1.]);
}

/// A bound below the income of a feasible plan is an error here.
fn bound_without_a_plan(c: &ScheduleCase) -> f64 {
    let options = SolveOptions {
        time_limit: 5.,
        ..Default::default()
    };
    let problem = SchedulingProblem::new(c).unwrap();
    match problem.bounded_report(&options, 1e-2).unwrap().outcome {
        BoundedOutcome::Verified(plan) => plan.bound.upper_bound,
        BoundedOutcome::Unverified { upper_bound, .. } => upper_bound,
    }
}

#[test]
fn flow_in_a_wide_channel_obeys_the_law_as_accurately_as_in_a_narrow_one() {
    // The supplying level rises by half a millimetre each hour.
    for width in [5., 50., 200.] {
        let bed = Section::channel(width).unwrap();
        let law = Passage::new(vec![Element::reach(FLOOR, bed, 1000., STRICKLER)]);
        let a = Reservoir {
            storage: Bounds::new(0., 1e13),
            initial_storage: 5e12,
            ..lake("A", 103., 0.)
        };
        let mut c = case(law.clone(), a, lake("B", 103., 0.), 4);
        c.system.reservoirs.remove(0);
        c.system.boundaries = vec![Boundary {
            name: "A".into(),
            head: Series::on_grid(&c.grid, vec![103., 103.0005, 103.001, 103.0015]),
        }];
        c.system.tunnels[0].capacity = 1e4;
        let s = replay(&mut c, &[1.; 4]);
        for t in 0..4 {
            // Boundaries follow the reservoirs.
            let flow = law.discharge(1., s.head[1][t], s.head[0][t]).unwrap();
            // The accuracy of 10 µm, near rest, in this channel.
            let accuracy = law.discharge(1., 103.00001, 103.).unwrap();
            assert!((s.tunnel_flow[0][t] - flow).abs() < 0.1 * accuracy);
        }
    }
}

#[test]
fn a_rating_that_water_below_can_hinder_needs_an_inverse() {
    let table =
        |x: &[f64], y: &[f64]| Element::rating(TableCurve::new(x.into(), y.into()).unwrap());
    let rising = || table(&[99., 100., 102.], &[0., 0., 20.]);
    let constant = || table(&[99., 100., 101., 102.], &[0., 0., 10., 10.]);
    let jumping = || table(&[100., 102.], &[5., 20.]);
    let hindered = |e| Passage::new(vec![Element::loss(1e-3), e]).discharge(1., 105., 99.);
    assert!(hindered(rising()).is_ok());
    assert!(hindered(constant()).is_err());
    assert!(hindered(jumping()).is_err());
    let falling = |elements| Passage::new(elements).free_discharge(1., 101.5);
    close(falling(vec![constant()]).unwrap(), 10., 1e-12);
    // A negligible loss leaves the rating as it is, also with a jump.
    let alone = falling(vec![jumping()]).unwrap();
    close(
        falling(vec![Element::loss(1e-9), jumping()]).unwrap(),
        alone,
        1e-6,
    );
    assert!(falling(vec![Element::loss(1e-9), constant()]).is_err());
    // No water passes below the table.
    let below = Passage::new(vec![jumping()]).free_discharge(1., 99.);
    assert_eq!(below.unwrap(), 0.);
}

#[test]
fn a_rated_gate_with_water_below_passes_more_when_it_opens() {
    let gate = |narrow: &[f64], wide: &[f64]| {
        let table = |y: &[f64]| TableCurve::new(vec![100., 101., 102.], y.to_vec()).unwrap();
        Passage::new(vec![Element::gate_with_rating(
            vec![0.5, 1.],
            vec![table(narrow), table(wide)],
        )])
    };
    // Between 102 and 101 m these would pass 10 m³/s half open and 1.4 open.
    let crossing = gate(&[0., 0., 10.], &[0., 9.9, 10.]);
    assert!(crossing.discharge(1., 102., 101.).is_err());
    // Water that falls freely depends on one level only.
    assert!(crossing.free_discharge(1., 102.).is_ok());
    let proportional = gate(&[0., 5., 15.], &[0., 10., 30.]);
    for target in [99., 100.5, 101.5] {
        let flow = |b| proportional.discharge(b, 101.8, target).unwrap();
        assert!(flow(0.5) < flow(0.75) && flow(0.75) < flow(1.));
    }
}

#[test]
fn a_gate_must_open_where_its_section_has_a_width() {
    let width = TableCurve::new(vec![0., 1., 2.], vec![0., 0., 3.]).unwrap();
    let section = Section {
        width,
        open_top: false,
    };
    let gate = Passage::new(vec![Element::gate(FLOOR, section)]);
    assert!(gate.discharge(0.3, 105., 101.).is_err());
    assert!(gate.discharge(0.8, 105., 101.).unwrap() > 0.);
    let mut c = case(gate, lake("A", 105., 0.), lake("B", 101., 0.), 1);
    c.system.tunnels[0].gate = Some(Gate::fixed(0.3));
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn a_gate_that_opens_by_a_hair_is_bounded() {
    // Water has a value in A only, so the gate stays as narrow as it can.
    let gate = Element::gate(98., Section::rectangle(4., 3.).unwrap());
    let a = valued(lake("A", 105., 1e-6), 0.001);
    let mut c = case(gate.into(), a, lake("B", 96., 1e-6), 2);
    c.system.tunnels[0].capacity = 200.;
    c.system.tunnels[0].gate = Some(Gate::between(5e-5, 1.));
    let flow = c.system.tunnels[0].passage.discharge(5e-5, 105., 96.);
    let lost = 0.001 * flow.unwrap() * 2. * 3600.;
    assert!(bound_without_a_plan(&c) >= -1.01 * lost);
}

#[test]
fn an_outfall_whose_rating_starts_above_zero_is_bounded() {
    let rating = TableCurve::new(vec![100., 110.], vec![5., 80.]).unwrap();
    for elements in [
        vec![Element::rating(rating.clone())],
        vec![Element::loss(1e-9), Element::rating(rating.clone())],
    ] {
        let upper = Reservoir {
            initial_storage: 5e6,
            ..lake("A", 105., 1e-6)
        };
        let mut c = case(
            Passage::new(elements),
            upper,
            valued(lake("B", 20., 1e-6), 0.001),
            12,
        );
        c.system.rivers = vec![River {
            minimum_flow: 0.,
            switching: Default::default(),
            name: "Brook".into(),
            source: "Below A".into(),
            target: "B".into(),
            capacity: 200.,
            transport: RiverTransport::Fixed { delay: 0. },
            allocation: 1.,
            inflow: 0.0.into(),
            water_value: 0.,
            history: Default::default(),
        }];
        c.system.tunnels[0].target = "Brook".into();
        c.system.tunnels[0].capacity = 200.;
        let s = replay(&mut c.clone(), &[1.; 12]);
        close(s.tunnel_flow[0][0], 42.5, 0.05);
        assert!(bound_without_a_plan(&c) >= s.objective);
    }
}
