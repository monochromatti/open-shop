//! Tunnels that run partly full, with a gate partway along them.
use openshop::*;
use std::collections::BTreeMap;

const SILL: f64 = 100.;
const HEIGHT: f64 = 5.;
const FRICTION: f64 = 2e-3;

/// Level `elevation + slope (V − 5e6)` in m for storage V in m³.
fn lake(name: &str, elevation: f64, slope: f64) -> Reservoir {
    Reservoir {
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
        operation: Default::default(),
    }
}
/// Conveyance relative to the full tunnel, linear in depth from 10% to 100%.
fn conveyance(depth: f64) -> f64 {
    (0.1 + 0.9 * depth / HEIGHT).clamp(0.1, 1.)
}
fn surface() -> Option<FreeSurface> {
    let table = TableCurve::new(vec![0., HEIGHT], vec![0.1, 1.]).unwrap();
    Some(FreeSurface::new(SILL, table).unwrap())
}
fn table(values: [f64; 3]) -> TableCurve {
    TableCurve::new(vec![0., 0.5, 1.], values.to_vec()).unwrap()
}
fn case(a: Reservoir, b: Reservoir, hours: usize) -> ScheduleCase {
    let mut tunnel = Tunnel::new("Link", "A", "B", 60., FRICTION);
    tunnel.free_surface = surface();
    ScheduleCase {
        terminal_values: vec![],
        soft_constraints: vec![],
        reserve_groups: vec![],
        flow_requirements: vec![],
        transport_substeps: 1,
        operations: vec![],
        system: HydroSystem {
            reservoirs: vec![a, b],
            tunnels: vec![tunnel],
            ..Default::default()
        },
        grid: (0..=hours).map(|t| t as f64).collect(),
        prices: vec![0.; hours],
        inflows: BTreeMap::new(),
        commitment: BTreeMap::new(),
    }
}
/// Fix the gate positions by an operating series, and replay them.
fn replay(c: &ScheduleCase, openings: &[f64]) -> Schedule {
    let mut c = c.clone();
    c.operations.push(OperationalSeries {
        object: Object::Tunnel("Link".into()),
        attribute: Attribute::Opening,
        times: c.grid[..openings.len()].to_vec(),
        values: openings.to_vec(),
    });
    let n = c.prices.len();
    let controls = Controls {
        head_guess: None,
        reserve_capacity: None,
        commitment: vec![],
        unit_flow: vec![],
        river_opening: vec![],
        tunnel_opening: c
            .system
            .tunnels
            .iter()
            .map(|t| {
                if t.name == "Link" {
                    openings.to_vec()
                } else {
                    vec![1.; n]
                }
            })
            .collect(),
    };
    let problem = SchedulingProblem::new(&c).unwrap();
    let s = problem.reconstruct(&controls).unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    s
}
fn flow(c: &ScheduleCase, opening: f64) -> f64 {
    replay(c, &[opening]).tunnel_flow[0][0]
}

/// Water level at the supplying end that drives `q > 0` into `outlet`, by
/// integrating dH/dx = R q² / κ² upstream along the tunnel in small steps.
/// The gate at `location` (share of the length from the supply) adds its loss
/// at the level on its supplying side.
fn supply_level(outlet: f64, q: f64, location: f64, gate: impl Fn(f64) -> f64) -> f64 {
    let slope = |h: f64| FRICTION * q * q / conveyance(h - SILL).powi(2);
    let march = |mut h: f64, share: f64| {
        let n = 20_000;
        let dx = share / f64::from(n);
        for _ in 0..n {
            let middle = h + slope(h) * dx / 2.;
            h += slope(middle) * dx;
        }
        h
    };
    let after = march(outlet.max(SILL), 1. - location);
    let mut before = after;
    for _ in 0..200 {
        before = after + gate(before) * q * q;
    }
    march(before, location)
}

#[test]
fn flow_matches_the_integrated_water_surface_in_both_directions() {
    let rated = GateLoss::new(
        vec![101., 104.],
        vec![table([1e-2, 3e-3, 1e-3]), table([2e-2, 3.6e-3, 1.5e-3])],
    )
    .unwrap();
    // Loss factor at half opening, between the two levels.
    let gate = |h: f64| 3e-3 + 6e-4 * ((h - 101.) / 3.).clamp(0., 1.);
    // Dry, partly full and submerged receiving ends.
    for (outlet, q) in [(90., 8.), (101., 12.), (103.5, 20.), (108., 30.)] {
        for location in [0., 0.3, 1.] {
            let supply = supply_level(outlet, q, location, gate);
            let mut c = case(lake("A", supply, 0.), lake("B", outlet, 0.), 1);
            c.system.tunnels[0].gate_loss = Some(rated.clone());
            c.system.tunnels[0].gate_location = location;
            let forward = flow(&c, 0.5);
            assert!((forward - q).abs() < 1e-5, "{outlet} {location} {forward}");
            // The same gate met from the other end.
            let mut c = case(lake("A", outlet, 0.), lake("B", supply, 0.), 1);
            c.system.tunnels[0].gate_loss = Some(rated.clone());
            c.system.tunnels[0].gate_location = 1. - location;
            assert!((flow(&c, 0.5) + q).abs() < 1e-5);
        }
    }
}

#[test]
fn a_submerged_tunnel_has_the_loss_of_one_resistance() {
    for loss in [None, Some(table([1., 5e-3, 1e-3]))] {
        for (a, b) in [(112., 107.), (108., 111.)] {
            let mut c = case(lake("A", a, 1e-6), lake("B", b, 1e-6), 3);
            c.system.tunnels[0].gate_loss = loss.clone().map(|g| GateLoss::of_opening(g).unwrap());
            c.system.tunnels[0].gate_location = 0.35;
            let mut full = c.clone();
            full.system.tunnels[0].free_surface = None;
            let (s, full) = (replay(&c, &[1., 0.5, 0.7]), replay(&full, &[1., 0.5, 0.7]));
            for t in 0..3 {
                assert!((s.tunnel_flow[0][t] - full.tunnel_flow[0][t]).abs() < 1e-7);
            }
        }
    }
}

#[test]
fn a_shallow_reservoir_drains_to_the_sill_and_refills_when_the_deep_one_rises() {
    // Shallow falls from 103 m; deep starts at 96 m, below the sill, and rises
    // above it on a large inflow. Both change by 1 m per 1e5 m³.
    let hours = 48;
    let mut c = case(lake("Shallow", 103., 1e-5), lake("Deep", 96., 1e-5), hours);
    c.system.tunnels[0].source = "Shallow".into();
    c.system.tunnels[0].target = "Deep".into();
    c.system.tunnels[0].gate_location = 0.5;
    let mut inflow = vec![0.; hours];
    inflow[30..40].fill(25.);
    c.inflows.insert("Deep".into(), inflow);
    let s = replay(&c, &vec![1.; hours]);
    let q = &s.tunnel_flow[0];
    assert!(q[0] > 5.);
    // One hourly step of the drainage may end slightly below the sill.
    assert!(s.head[0].iter().all(|h| *h > SILL - 1e-3));
    assert!((s.head[0][29] - SILL).abs() < 0.2 && q[29] < 0.05 * q[0]);
    assert!(q[..29].windows(2).all(|w| w[1] < w[0]));
    assert!(q[39] < -5., "the deep reservoir refills the shallow one");
    let moved: f64 = q.iter().map(|q| q * 3600.).sum();
    let supplied = 10. * 25. * 3600.;
    assert!((s.storage[0][hours] - (5e6 - moved)).abs() < 1e-2);
    assert!((s.storage[1][hours] - (5e6 + moved + supplied)).abs() < 1e-2);
}

#[test]
fn both_ends_below_the_sill_exchange_no_water() {
    let c = case(lake("A", 99., 1e-6), lake("B", 95., 1e-6), 2);
    let s = replay(&c, &[1., 0.5]);
    assert!(s.tunnel_flow[0].iter().all(|q| q.abs() < 1e-9));
}

#[test]
fn a_closed_gate_isolates_the_ends_and_a_partial_one_throttles() {
    let mut c = case(lake("A", 104., 1e-6), lake("B", 101., 1e-6), 4);
    let gate = table([0.1, 1e-2, 0.]);
    c.system.tunnels[0].gate_loss = Some(GateLoss::of_opening(gate).unwrap());
    c.system.tunnels[0].gate_location = 0.4;
    c.system.tunnels[0].gate_positions = vec![0.];
    c.system.tunnels[0].continuous_opening = Some(Bounds::new(0.1, 1.));
    let s = replay(&c, &[1., 0.6, 0.2, 0.]);
    let q = &s.tunnel_flow[0];
    assert!(q[0] > q[1] && q[1] > q[2] && q[2] > 0.);
    assert_eq!(q[3], 0.);
    assert!(s.head[0][3] > s.head[1][3] + 2.);
}

#[test]
fn a_pressure_junction_divides_water_from_a_partly_full_tunnel() {
    // A supplies the hub through the free-surface tunnel, and the hub feeds B
    // and C through full tunnels of loss factors 0.02 and 0.08.
    let mut c = case(lake("A", 104., 0.), lake("B", 90., 0.), 1);
    c.system.reservoirs.push(lake("C", 90., 0.));
    c.system.junctions.push(Junction {
        name: "Hub".into(),
        head: Bounds::new(80., 120.),
    });
    c.system.tunnels[0].target = "Hub".into();
    c.system.tunnels.extend([
        Tunnel::new("To B", "Hub", "B", 60., 0.02),
        Tunnel::new("To C", "Hub", "C", 60., 0.08),
    ]);
    let s = replay(&c, &[1.]);
    let [q, b, d] = [0, 1, 2].map(|e| s.tunnel_flow[e][0]);
    assert!((q - b - d).abs() < 1e-6 && (b - 2. * d).abs() < 1e-6);
    let hub = 90. + 0.02 * b * b;
    assert!((supply_level(hub, q, 0., |_| 0.) - 104.).abs() < 1e-5);
}

#[test]
fn replay_converges_in_time_through_the_transition() {
    let mut c = case(lake("A", 106., 2e-6), lake("B", 98., 2e-6), 24);
    c.system.tunnels[0].gate_location = 0.5;
    let s = replay(&c, &[1.; 24]);
    assert!(s.head[0][0] > SILL + HEIGHT && s.head[0][23] < SILL + HEIGHT);
    let (fine, error) = SchedulingProblem::new(&c)
        .unwrap()
        .validate_replay(&s, &TimeAccuracy::default())
        .unwrap();
    assert!(fine.validation.feasible && error.converged());
}

#[test]
fn input_is_checked_and_survives_a_json_round_trip() {
    let mut c = case(lake("A", 104., 0.), lake("B", 101., 0.), 1);
    let rated = |rise: f64| {
        let curves = vec![table([1., 1e-3, 1e-3]), table([1., 1e-3 + rise, 1e-3])];
        Some(GateLoss::new(vec![101., 102.], curves).unwrap())
    };
    // At 60 m³/s the loss may rise by 1 m per metre: 1/3600 = 2.78e-4.
    c.system.tunnels[0].gate_positions = vec![0., 0.5, 1.];
    c.system.tunnels[0].gate_loss = rated(2.7e-4);
    let json = serde_json::to_string(&c).unwrap();
    let read: ScheduleCase = serde_json::from_str(&json).unwrap();
    assert_eq!(read.system.tunnels, c.system.tunnels);
    assert_eq!(flow(&c, 0.5), flow(&read, 0.5));
    let rejected = |edit: &dyn Fn(&mut Tunnel)| {
        let mut bad = c.clone();
        edit(&mut bad.system.tunnels[0]);
        matches!(SchedulingProblem::new(&bad), Err(Error::Input(_)))
    };
    assert!(rejected(&|t| t.gate_loss = rated(2.9e-4)));
    assert!(rejected(&|t| t.gate_location = 1.1));
    assert!(rejected(&|t| t.loss_factor = 0.));
    assert!(rejected(&|t| {
        t.source_mouth = Some(TunnelMouth {
            elevation: 100.,
            weir_coefficient: 1.,
        });
    }));
    for (depth, value) in [
        ([1., 5.], [0., 1.]),
        ([0., 5.], [0., 0.9]),
        ([0., 5.], [1.2, 1.]),
    ] {
        let curve = TableCurve::new(depth.to_vec(), value.to_vec()).unwrap();
        assert!(FreeSurface::new(SILL, curve).is_err());
    }
    assert!(GateLoss::new(vec![], vec![table([1.; 3]), table([1.; 3])]).is_err());
    assert!(GateLoss::new(vec![2., 1.], vec![table([1.; 3]), table([1.; 3])]).is_err());
}

#[test]
fn optimization_refuses_a_loss_it_cannot_represent() {
    let free = case(lake("A", 104., 0.), lake("B", 101., 0.), 1);
    let mut rated = free.clone();
    rated.system.tunnels[0].free_surface = None;
    let curves = vec![table([1., 1e-3, 0.]), table([1., 9e-4, 0.])];
    rated.system.tunnels[0].gate_loss = Some(GateLoss::new(vec![101., 102.], curves).unwrap());
    for c in [free, rated] {
        let s = replay(&c, &[1.]);
        let options = SolveOptions::default();
        let mut problem = SchedulingProblem::new(&c).unwrap();
        let controls = s.controls().unwrap();
        let refused = |e: Option<Error>| {
            assert!(matches!(e, Some(Error::Input(m)) if m.contains("Link: optimization")));
        };
        refused(problem.solve(&options).err());
        refused(problem.solve_from(&controls, &options).err());
        refused(problem.refine(&controls, &options).err());
        refused(problem.solve_with_gap(&options, 0.1).err());
        refused(problem.objective_bound(&s, BoundScope::Case, 1.).err());
        refused(
            problem
                .improve_with_bound(&s, BoundScope::Case, &options)
                .err(),
        );
        refused(problem.inflow_values(&s, &options).err());
    }
}
