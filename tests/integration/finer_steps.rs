//! Storage, tunnel flow and pressure depend on the time steps while discharge
//! is held. A schedule at one of their limits must keep it on finer steps too.
use openshop::*;
use serde_json::json;

/// An upper lake feeds a lower one through an open tunnel. Water left at the
/// end is worthless, so the unit empties the lower lake as far as it may.
fn joined_lakes(start: f64, tunnel_capacity: f64, intake_min: f64) -> ScheduleCase {
    let lake = |name: &str, volume: f64, start: f64, bottom: f64, slope: f64| {
        json!({"name": name, "storage": {"min": 0., "max": volume}, "initial_storage": start,
               "level": {"kind": "polynomial", "reference_volume": 0., "elevation": bottom,
                         "slope": slope, "curvature": 0.}})
    };
    serde_json::from_value(json!({
        "system": {
            "reservoirs": [lake("Upper", 4e5, 3e5, 100., 2e-5), lake("Lower", 2e5, start, 98., 4e-5)],
            "boundaries": [{"name": "Sea", "head": 0.}],
            "tunnels": [
                {"name": "Link", "source": "Upper", "target": "Lower", "capacity": tunnel_capacity,
                 "passage": [{"kind": "loss", "factor": 0.02}]},
                {"name": "Headrace", "source": "Lower", "target": "Intake", "capacity": 60.,
                 "passage": [{"kind": "loss", "factor": 0.002}]}],
            "plants": [{"name": "Plant", "source": "Intake", "target": "Sea"}],
            "units": [{"name": "Unit", "plant": "Plant", "flow": {"min": 2., "max": 40.},
                       "power": {"min": 0., "max": 60.}, "head": {"min": 10., "max": 130.},
                       "efficiency": {"kind": "quadratic", "peak": 0.9, "best_flow": 25.,
                                      "flow_curvature": 1e-4}}]
        },
        "grid": [0., 1., 2., 3., 4.],
        "prices": {"times": [0., 1., 2., 3.], "values": [80., 60., 40., 30.]},
        "limits": [{"name": "Intake head", "quantity": {"level": "Intake"}, "min": intake_min}]
    }))
    .unwrap()
}

/// Verified schedule, replayed independently on finer steps.
fn solve(case: &ScheduleCase) -> Schedule {
    let options = SolveOptions {
        time_limit: 10.,
        ..Default::default()
    };
    let mut problem = SchedulingProblem::new(case).unwrap();
    let schedule = problem.solve(&options).unwrap();
    assert!(schedule.validation.feasible, "{:?}", schedule.validation);
    let (fine, error) = problem
        .validate_replay(&schedule, &options.time_accuracy)
        .unwrap();
    assert!(fine.validation.feasible, "{:?}", fine.validation);
    assert!(error.converged());
    schedule
}

#[test]
fn a_lake_fed_by_an_open_tunnel_can_be_emptied() {
    let schedule = solve(&joined_lakes(3e4, 60., 50.));
    let least = schedule.storage[1]
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    assert!((-0.02..20.).contains(&least), "{least}");
    let income = schedule.objective;
    assert!(income > 3590., "{income}");
}

#[test]
fn an_open_tunnel_can_run_at_its_capacity() {
    let schedule = solve(&joined_lakes(1.3e5, 12., 50.));
    let most = schedule.tunnel_flow[0].iter().copied().fold(0., f64::max);
    assert!((11.95..=12.00001).contains(&most), "{most}");
}

#[test]
fn the_head_at_an_intake_can_come_down_to_its_limit() {
    let schedule = solve(&joined_lakes(1.3e5, 60., 99.5));
    let least = schedule.head[2]
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    // Heads are reported at the middle of each step, the limit holds to its end.
    assert!((99.5..99.6).contains(&least), "{least}");
    let income = schedule.objective;
    assert!(income > 3860., "{income}");
}
