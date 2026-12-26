use openshop::*;
fn lake() -> Reservoir {
    Reservoir {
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
    }
}
fn case() -> ScheduleCase {
    let e = Tunnel::new("Link", "Lake", "Sea", 10., Element::loss_gate(5.));
    ScheduleCase::new(
        HydroSystem {
            reservoirs: vec![lake()],
            boundaries: vec![Boundary {
                name: "Sea".into(),
                head: 0.0.into(),
            }],
            plants: vec![Plant::new("Station", "Lake", "Sea")],
            units: vec![Unit::new(
                "Unit",
                "Station",
                Bounds::new(1., 5.),
                Bounds::new(0., 10.),
                Bounds::new(90., 110.),
                Efficiency::constant(0.9),
            )],
            tunnels: vec![e],
            ..Default::default()
        },
        vec![0., 0.5, 1., 1.5, 2.],
        vec![100.; 4],
    )
}
/// Let a gate follow a course that begins with where it stands.
fn positions(c: &mut ScheduleCase, tunnel: usize, times: Vec<f64>, values: Vec<f64>) {
    let tunnel = &mut c.system.tunnels[tunnel];
    let gate = tunnel.gate.get_or_insert(Gate::fixed(1.));
    let [Opening::At(before)] = gate.openings[..] else {
        panic!("one course for each gate")
    };
    let times = [vec![0.], times].concat();
    let course = [vec![before], values].concat();
    let mut openings = course.clone();
    openings.sort_by(f64::total_cmp);
    openings.dedup();
    gate.openings = openings.into_iter().map(Opening::At).collect();
    c.limits.push(
        Limit::new(
            format!("{} course", tunnel.name),
            Quantity::opening(&tunnel.name),
        )
        .equal(Series::steps(times, course)),
    );
}
fn wait(c: &mut ScheduleCase, hours: f64) {
    c.system.closure_waits.push(ClosureWait {
        tunnels: vec!["Link".into()],
        plants: vec!["Station".into()],
        hours,
    });
}
fn open_gates() -> Limit {
    let names = ["Link", "Other"].map(String::from).to_vec();
    Limit::new("Open gates", Quantity::OpenGates(names))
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
fn closing_a_gate_stops_protected_units_and_reopening_does_not_cancel_the_wait() {
    let mut c = case();
    positions(&mut c, 0, vec![0.5, 1.], vec![0., 1.]);
    wait(&mut c, 1.);
    let s = solve(&c);
    assert_eq!(s.commitment[0], vec![true, false, false, true]);
}
#[test]
fn closure_waits_interact_with_minimum_operating_times() {
    let mut c = case();
    c.system.units[0].switching.minimum_up_time = 0.75;
    positions(&mut c, 0, vec![0.5, 1.], vec![0., 1.]);
    wait(&mut c, 1.);
    let s = solve(&c);
    assert_eq!(s.commitment[0], vec![false, false, false, true]);
}
#[test]
fn a_pending_wait_uses_history_and_survives_reopening() {
    let mut c = case();
    c.grid = vec![0., 0.5, 1., 1.5];
    c.prices = Series::on_grid(&c.grid, vec![100.; 3]);
    c.system.tunnels[0].gate = Some(Gate::fixed(0.));
    // The gate closed, and the unit stopped, a quarter of an hour ago.
    c.system.tunnels[0].gate.as_mut().unwrap().history =
        History::steps(vec![-1., -0.25, 0.], vec![1., 0.]);
    let stopped = |hours: f64| History::steps(vec![-hours, 0.], vec![0.]);
    c.system.units[0].history.on = stopped(0.25);
    positions(&mut c, 0, vec![0.5], vec![1.]);
    wait(&mut c, 1.);
    let s = solve(&c);
    assert_eq!(s.commitment[0], vec![false, false, true]);
    c.system.units[0].history.on = stopped(0.1);
    assert!(SchedulingProblem::new(&c).is_err());
}
#[test]
fn changing_between_positive_positions_is_not_a_closure() {
    let mut c = case();
    positions(&mut c, 0, vec![0.5], vec![0.5]);
    wait(&mut c, 1.);
    let s = solve(&c);
    assert!(s.commitment[0].iter().all(|on| *on));
}
#[test]
fn positive_positions_count_as_open_at_zero_flow() {
    let mut c = case();
    c.system.units.clear();
    c.system.plants.clear();
    c.grid = vec![0., 1.];
    c.prices = Series::on_grid(&c.grid, vec![0.]);
    c.system.junctions.push(Junction {
        name: "Hub".into(),
        head: Bounds::new(0., 200.),
    });
    c.system.tunnels[0].target = "Hub".into();
    c.system.tunnels[0].gate = Some(Gate::positions([0., 1.]));
    let mut other = c.system.tunnels[0].clone();
    other.name = "Other".into();
    c.system.tunnels.push(other);
    c.limits.push(open_gates().equal(1.));
    let s = solve(&c);
    assert_eq!(s.tunnel_opening.iter().filter(|row| row[0] > 0.).count(), 1);
    assert!(s.tunnel_flow.iter().flatten().all(|q| q.abs() < 1e-7));
}
#[test]
fn time_dependent_open_counts_choose_one_then_two_parallel_tunnels() {
    let mut c = case();
    c.system.units.clear();
    c.system.plants.clear();
    c.grid = vec![0., 1., 2.];
    c.prices = Series::on_grid(&c.grid, vec![0.; 2]);
    c.system.tunnels[0].gate = Some(Gate::positions([0., 1.]));
    let mut other = c.system.tunnels[0].clone();
    other.name = "Other".into();
    c.system.tunnels.push(other);
    c.limits
        .push(open_gates().equal(Series::steps(vec![0., 1.], vec![1., 2.])));
    let s = solve(&c);
    assert_eq!(s.tunnel_opening.iter().filter(|row| row[0] > 0.).count(), 1);
    assert_eq!(s.tunnel_opening.iter().filter(|row| row[1] > 0.).count(), 2);
}
#[test]
fn closing_a_zero_flow_gate_still_triggers_a_wait() {
    let mut c = case();
    c.system.junctions.push(Junction {
        name: "Hub".into(),
        head: Bounds::new(0., 200.),
    });
    c.system.tunnels[0].target = "Hub".into();
    let mut other = Tunnel::new("Other", "Lake", "Hub", 10., Element::loss_gate(5.));
    other.gate = Some(Gate::fixed(0.));
    c.system.tunnels.push(other);
    positions(&mut c, 0, vec![0.5], vec![0.]);
    positions(&mut c, 1, vec![0.5], vec![1.]);
    wait(&mut c, 1.);
    let s = solve(&c);
    assert_eq!(s.commitment[0], vec![true, false, false, true]);
    assert!(s.tunnel_flow.iter().flatten().all(|q| q.abs() < 1e-7));
}
#[test]
fn impossible_counts_and_unknown_tunnels_are_rejected() {
    let gates = |names: &[&str]| {
        let names = names.iter().map(|&n| n.into()).collect();
        Limit::new("Count", Quantity::OpenGates(names))
    };
    for limit in [
        gates(&["Link"]).min(2.),
        gates(&["Link"]).equal(0.5),
        gates(&["Link", "Link"]).max(1.),
        gates(&["Unknown"]).max(1.),
    ] {
        let mut c = case();
        c.limits.push(limit.clone());
        assert!(SchedulingProblem::new(&c).is_err(), "{limit:?}");
    }
    let mut c = case();
    wait(&mut c, 1.);
    c.system.closure_waits[0].tunnels = vec!["Unknown".into()];
    assert!(SchedulingProblem::new(&c).is_err());
}

#[test]
fn prescribed_units_cannot_bypass_a_gate_closure_wait() {
    let mut c = case();
    crate::prescribe(&mut c, "Unit", vec![true; 4]);
    positions(&mut c, 0, vec![0.5], vec![0.]);
    wait(&mut c, 1.);
    let s = SchedulingProblem::new(&c)
        .unwrap()
        .solve(&SolveOptions {
            time_limit: 3.,
            ..Default::default()
        })
        .unwrap();
    assert!(!s.validation.feasible);
}

#[test]
fn restart_carries_a_pending_closure_wait_and_gate_adjustment_cost() {
    let mut c = case();
    positions(&mut c, 0, vec![0.5, 1.], vec![0., 1.]);
    wait(&mut c, 1.);
    c.system.tunnels[0].gate.as_mut().unwrap().adjustment_cost = 12.;
    let full = solve(&c);
    let problem = SchedulingProblem::new(&c).unwrap();
    let next = problem.restart_case(&full, 1.).unwrap();
    let suffix = solve(&next);
    assert_eq!(suffix.commitment[0], vec![false, true]);
    assert_eq!(suffix.tunnel_opening[0], vec![1., 1.]);
    assert!((suffix.gate_adjustment_cost - 12.).abs() < 1e-10);
    let expected_storage = full.storage[0].last().unwrap();
    assert!((suffix.storage[0].last().unwrap() - expected_storage).abs() < 1e-4);
}

#[test]
fn successive_restarts_accumulate_running_time_and_past_closures() {
    let mut c = case();
    c.system.units[0].switching.minimum_up_time = 1.;
    positions(&mut c, 0, vec![0.5, 1.], vec![0., 1.]);
    wait(&mut c, 0.5);
    crate::prescribe(&mut c, "Unit", vec![false, false, true, true]);
    let schedule = solve(&c);
    let problem = SchedulingProblem::new(&c).unwrap();
    let next = problem.restart_case(&schedule, 0.5).unwrap();
    let problem = SchedulingProblem::new(&next).unwrap();
    let next = problem.restart_case(&solve(&next), 1.5).unwrap();
    let unit = &next.system.units[0].history;
    assert_eq!(unit.on, History::steps(vec![0., 1., 1.5], vec![0., 1.]));
    let gate = next.system.tunnels[0].gate.as_ref().unwrap();
    assert_eq!(
        gate.history,
        History::steps(vec![0., 0.5, 1., 1.5], vec![1., 0., 1.])
    );
    // The unit has run for half an hour of the hour it must run.
    let mut stopped = next.clone();
    crate::prescribe(&mut stopped, "Unit", vec![false]);
    assert!(SchedulingProblem::new(&stopped).is_err());
    assert!(SchedulingProblem::new(&next).is_ok());
}
