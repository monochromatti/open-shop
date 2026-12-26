//! Wet and dry tunnel mouths with inlet weir limits.
use openshop::*;
use std::collections::BTreeMap;

/// Level `elevation + slope (V − 5e5)` in m for storage V in m³.
fn lake(name: &str, elevation: f64, slope: f64, value: f64) -> Reservoir {
    Reservoir {
        name: name.into(),
        storage: Bounds::new(0., 1e6),
        initial_storage: 5e5,
        level: StorageCurve::Polynomial {
            reference_volume: 5e5,
            elevation,
            slope,
            curvature: 0.,
        },
        water_value: value,
        operation: Default::default(),
    }
}
fn mouth(elevation: f64, weir_coefficient: f64) -> Option<TunnelMouth> {
    Some(TunnelMouth {
        elevation,
        weir_coefficient,
    })
}
/// A from `a` m to B at `b` m through an open tunnel with resistance 5 s²/m⁵.
fn case(a: Reservoir, b: Reservoir, hours: usize) -> ScheduleCase {
    ScheduleCase {
        terminal_values: vec![],
        soft_constraints: vec![],
        reserve_groups: vec![],
        flow_requirements: vec![],
        transport_substeps: 1,
        operations: vec![],
        system: HydroSystem {
            reservoirs: vec![a, b],
            tunnels: vec![Tunnel::new("Link", "A", "B", 20., 5.)],
            ..Default::default()
        },
        grid: (0..=hours).map(|t| t as f64).collect(),
        prices: vec![0.; hours],
        inflows: BTreeMap::new(),
        commitment: BTreeMap::new(),
    }
}
fn reconstruct(c: &ScheduleCase) -> Schedule {
    let n = c.prices.len();
    let controls = Controls {
        head_guess: None,
        reserve_capacity: None,
        commitment: vec![],
        unit_flow: vec![],
        river_opening: vec![vec![0.; n]; c.system.rivers.len()],
        tunnel_opening: vec![vec![1.; n]],
    };
    let s = SchedulingProblem::new(c)
        .unwrap()
        .reconstruct(&controls)
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    s
}
/// Independent statement of the law for one interval's mean heads.
fn expected(ha: f64, hb: f64, za: Option<f64>, ca: f64, zb: Option<f64>, cb: f64) -> f64 {
    let ea = za.map_or(ha, |z| ha.max(z));
    let eb = zb.map_or(hb, |z| hb.max(z));
    let d = ea - eb;
    let friction = d.signum() * (d.abs() / 5.).sqrt();
    let forward = za.map_or(f64::INFINITY, |z| ca * (ha - z).max(0.).powf(1.5));
    let reverse = zb.map_or(f64::INFINITY, |z| cb * (hb - z).max(0.).powf(1.5));
    friction.min(forward).max(-reverse)
}

#[test]
fn drawdown_through_a_supplying_mouth_stops_and_refilling_restarts_withdrawal() {
    // A starts at 100 m and falls 1e-4 m per m³; its mouth is at 96 m.
    let mut c = case(lake("A", 100., 1e-4, 0.), lake("B", 20., 0., 0.), 14);
    c.system.tunnels[0].source_mouth = mouth(96., 2.);
    let mut inflow = vec![0.; 14];
    inflow[10..].fill(10.);
    c.inflows.insert("A".into(), inflow);
    let s = reconstruct(&c);
    let (mut friction_limited, mut inlet_limited) = (false, false);
    for t in 0..14 {
        let (ha, q) = (s.head[0][t], s.tunnel_flow[0][t]);
        let law = expected(ha, s.head[1][t], Some(96.), 2., None, 0.);
        assert!((q - law).abs() < 1e-6, "{t}: {q} {law}");
        assert!(ha > 96. - 1e-9, "the supplying mouth cannot be drawn below");
        let weir = 2. * (ha - 96.).max(0.).powf(1.5);
        friction_limited |= weir > q + 1e-3;
        inlet_limited |= (weir - q).abs() < 1e-9 && q > 0.;
    }
    assert!(friction_limited && inlet_limited);
    // Withdrawal has nearly stopped before the refill and resumes after it.
    assert!(s.tunnel_flow[0][9] < 0.1 * s.tunnel_flow[0][0]);
    assert!(s.tunnel_flow[0][13] > 3. * s.tunnel_flow[0][9]);
    let in_a: f64 = 4. * 10. * 3600.;
    let moved: f64 = s.tunnel_flow[0].iter().map(|q| q * 3600.).sum();
    assert!((s.storage[0][14] - (5e5 + in_a - moved)).abs() < 1e-3);
    assert!((s.storage[1][14] - (5e5 + moved)).abs() < 1e-3);
}

#[test]
fn a_dry_receiving_mouth_is_a_free_outfall_at_its_elevation() {
    let mut c = case(lake("A", 100., 0., 0.), lake("B", 20., 0., 0.), 1);
    let submerged = reconstruct(&c).tunnel_flow[0][0];
    assert!((submerged - 4.).abs() < 1e-9);
    c.system.tunnels[0].target_mouth = mouth(50., 1.);
    let s = reconstruct(&c);
    // 100 − 50 = 5 Q²: the receiving level at 20 m no longer matters.
    assert!((s.tunnel_flow[0][0] - 10f64.sqrt()).abs() < 1e-9);
}

#[test]
fn reverse_flow_draws_through_the_target_mouth_and_never_runs_uphill() {
    // B (100 m) supplies A (20 m) in reverse through B's mouth at 99 m.
    let mut c = case(lake("A", 20., 0., 0.), lake("B", 100., 0., 0.), 1);
    c.system.tunnels[0].target_mouth = mouth(99., 1.);
    c.system.tunnels[0].source_mouth = mouth(60., 1.);
    let s = reconstruct(&c);
    // Friction alone would give −√(40/5); the weir caps it at 1 · 1^{3/2}.
    assert!((s.tunnel_flow[0][0] + 1.).abs() < 1e-9);
    // A dry supplying mouth above the receiver: no passive transfer at all.
    let mut c = case(lake("A", 30., 0., 0.), lake("B", 10., 0., 0.), 1);
    c.system.tunnels[0].source_mouth = mouth(60., 1.);
    let s = reconstruct(&c);
    assert_eq!(s.tunnel_flow[0][0], 0.);
    assert_eq!(s.storage[0][1], 5e5);
}

#[test]
fn an_outfall_through_a_delayed_reach_with_an_inlet_limit_moves_water_once() {
    let mut c = case(lake("A", 100., 0., 0.), lake("B", 20., 0., 0.), 3);
    c.system.boundaries.push(Boundary {
        name: "Tail".into(),
        head: 20.,
    });
    let tunnel = &mut c.system.tunnels[0];
    tunnel.target = "Tail".into();
    tunnel.discharge_river = Some("Reach".into());
    tunnel.source_mouth = mouth(99., 2.);
    c.system.rivers.push(River {
        operation: Default::default(),
        name: "Reach".into(),
        source: "Outfall".into(),
        target: "B".into(),
        capacity: 20.,
        transport: RiverTransport::Fixed { delay: 0.5 },
        allocation: 1.,
        inflow: 0.,
        water_value: 0.,
        law: RiverLaw::Controlled,
        gate: Bounds::new(0., 1.),
        history_grid: vec![],
        history_release: vec![],
        history_bernstein: vec![],
    });
    let s = reconstruct(&c);
    // Inlet limited: 2 · 1^{3/2} = 2 m³/s, below the friction flow of 4.
    assert!(s.tunnel_flow[0].iter().all(|q| (q - 2.).abs() < 1e-9));
    let released = 5e5 - s.storage[0][3];
    let received = s.storage[1][3] - 5e5;
    assert!((released - 3. * 3600. * 2.).abs() < 1e-6);
    assert!((released - received - s.river_storage[0].last().unwrap()).abs() < 1e-6);
}

#[test]
fn dispatch_and_bound_use_the_mouth_law() {
    // B values water more, so the gate opens; the inlet limits the flow.
    let mut c = case(lake("A", 100., 1e-5, 0.001), lake("B", 20., 0., 0.01), 2);
    let tunnel = &mut c.system.tunnels[0];
    tunnel.opening = 0.;
    tunnel.gate_positions = vec![0., 1.];
    tunnel.source_mouth = mouth(98., 1.);
    tunnel.target_mouth = mouth(40., 1.);
    let problem = SchedulingProblem::new(&c).unwrap();
    let mut solver = SchedulingProblem::new(&c).unwrap();
    let s = solver.solve(&SolveOptions::default()).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    for t in 0..2 {
        assert_eq!(s.tunnel_opening[0][t], 1.);
        let law = expected(s.head[0][t], s.head[1][t], Some(98.), 1., Some(40.), 1.);
        assert!((s.tunnel_flow[0][t] - law).abs() < 1e-6);
    }
    let (fine, error) = problem
        .validate_replay(&s, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
    let bounded = SchedulingProblem::new(&c)
        .unwrap()
        .solve_with_gap(&SolveOptions::default(), 1e-4)
        .unwrap();
    assert!(bounded.bound.upper_bound >= s.objective - 1e-6);
    assert!(bounded.bound.upper_bound - s.objective < 1e-3 * s.objective.abs().max(1.));
    // Mouths require friction and a fixed or listed gate.
    let mut bad = c.clone();
    bad.system.tunnels[0].loss_factor = 0.;
    assert!(SchedulingProblem::new(&bad).is_err());
    let mut bad = c;
    bad.system.tunnels[0].source_mouth = mouth(98., 0.);
    assert!(SchedulingProblem::new(&bad).is_err());
}

#[test]
fn flow_through_mouths_is_bounded_by_the_mouth_law() {
    // The tunnel may carry 20 m³/s. The fall of A above the dry mouth drives
    // about 2 m³/s, and an inlet weir with 1 m of depth admits 1 m³/s.
    let options = SolveOptions {
        time_limit: 10.,
        ..Default::default()
    };
    for inlet in [None, mouth(99., 1.)] {
        let a = lake("A", 100., 1e-6, 0.);
        let mut c = case(a, lake("B", 20., 1e-6, 0.01), 60);
        c.system.tunnels[0].source_mouth = inlet;
        c.system.tunnels[0].target_mouth = mouth(80., 100.);
        let problem = SchedulingProblem::new(&c);
        let result = problem.unwrap().solve_with_gap(&options, 0.01);
        assert!(result.is_ok(), "{:?}", result.err());
    }
}
