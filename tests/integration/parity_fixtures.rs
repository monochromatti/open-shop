//! Physical parity fixtures (examples/data/parity) with an independent check
//! of water conservation and of the signed objective from schedule arrays.
use openshop::*;

fn fixture(name: &str) -> ScheduleCase {
    let path = format!(
        "{}/examples/data/parity/{name}.json",
        env!("CARGO_MANIFEST_DIR")
    );
    serde_json::from_reader(std::fs::File::open(path).unwrap()).unwrap()
}

/// ∫ rate dt in m³ over a partition in hours.
fn volume(rates: &[f64], grid: &[f64]) -> f64 {
    rates
        .iter()
        .zip(grid.windows(2))
        .map(|(q, w)| q * 3600. * (w[1] - w[0]))
        .sum()
}

/// Horizon water balance of every reservoir and river reach, from the
/// schedule arrays alone: storage change equals natural inflow, machine and
/// tunnel transfers, river withdrawals and routed arrivals; a reach's initial
/// inventory plus its releases equals its arrivals plus final inventory.
fn check_water(case: &ScheduleCase, s: &Schedule) -> Result<(), String> {
    let sys = &case.system;
    let rates = |q: &Series| -> Vec<f64> {
        let hours = &case.grid[..case.grid.len() - 1];
        hours.iter().map(|&t| q.at(t).unwrap()).collect()
    };
    for (r, reservoir) in sys.reservoirs.iter().enumerate() {
        let name = &reservoir.name;
        let mut expected = volume(&rates(&reservoir.inflow), &case.grid);
        for (g, unit) in sys.units.iter().enumerate() {
            let plant = sys.plants.iter().find(|p| p.name == unit.plant).unwrap();
            let moved = volume(&s.unit_flow[g], s.time.unit_flow(g));
            expected +=
                moved * (f64::from(plant.target == *name) - f64::from(plant.source == *name));
        }
        for (e, t) in sys.tunnels.iter().enumerate() {
            let moved = volume(&s.tunnel_flow[e], s.time.tunnel(e));
            expected += moved * (f64::from(t.target == *name) - f64::from(t.source == *name));
        }
        for (e, river) in sys.rivers.iter().enumerate() {
            if river.source == *name {
                expected -= volume(&s.river_withdrawal[e], s.time.river_withdrawal(e));
            }
            if river.target == *name {
                expected += s.river_arrival_volume[e].iter().sum::<f64>();
            }
        }
        let change = s.storage[r].last().unwrap() - s.storage[r][0];
        if (change - expected).abs() > 0.05
            || (s.storage[r][0] - reservoir.initial_storage).abs() > 1e-6
        {
            return Err(format!(
                "{name}: storage change {change} m³, balance {expected} m³"
            ));
        }
    }
    for (e, river) in sys.rivers.iter().enumerate() {
        let released = volume(&s.river_release[e], s.time.river_arrival(e));
        let inventory = &s.river_storage[e];
        let arrived: f64 = s.river_arrival_volume[e].iter().sum();
        let residual = inventory[0] + released - arrived - inventory.last().unwrap();
        if residual.abs() > 0.05 {
            return Err(format!(
                "{}: {residual} m³ of reach water unaccounted",
                river.name
            ));
        }
    }
    Ok(())
}

/// Signed objective: delivered energy less pumping consumption at the interval
/// prices, plus the value of stored and in-transit water relative to the start.
fn recompute_objective(case: &ScheduleCase, s: &Schedule) -> f64 {
    let sys = &case.system;
    let mut value = 0.;
    for (g, unit) in sys.units.iter().enumerate() {
        let grid = s.time.unit_power(g);
        for (k, p) in s.unit_power[g].iter().enumerate() {
            let middle = (grid[k] + grid[k + 1]) / 2.;
            let sign = if unit.mode == UnitMode::Pump { -1. } else { 1. };
            value += sign * case.prices.at(middle).unwrap() * p * (grid[k + 1] - grid[k]);
        }
    }
    for (r, reservoir) in sys.reservoirs.iter().enumerate() {
        value += reservoir.water_value * (s.storage[r].last().unwrap() - reservoir.initial_storage);
    }
    for (e, river) in sys.rivers.iter().enumerate() {
        value += river.water_value * (s.river_storage[e].last().unwrap() - s.river_storage[e][0]);
    }
    value
}

#[test]
fn fixtures_solve_to_verified_schedules_with_independent_water_and_value() {
    for name in ["submerged_cascade", "dispersed_reach", "pump_gate_network"] {
        let mut case = fixture(name);
        if name == "pump_gate_network" {
            // The full day only lengthens the unit commitment search.
            case.grid.truncate(13);
        }
        let mut problem = SchedulingProblem::new(&case).unwrap();
        let s = problem
            .solve(&SolveOptions {
                time_limit: 20.,
                ..Default::default()
            })
            .unwrap();
        let error = s
            .time_error
            .as_ref()
            .map_or(f64::INFINITY, |e| e.normalized_max);
        assert!(
            s.validation.feasible && error <= 1.,
            "{name}: {:?} {error}",
            s.validation
        );
        check_water(&case, &s).unwrap_or_else(|e| panic!("{name}: {e}"));
        let objective = recompute_objective(&case, &s);
        assert!(
            (objective - s.objective).abs() < 1e-6 * s.objective.abs(),
            "{name}: {objective} vs {}",
            s.objective
        );
        assert!((problem.objective_components(&s).unwrap().total() - s.objective).abs() < 1e-6);
    }
}

#[test]
fn a_transfer_changes_stored_value_by_the_difference_of_water_values() {
    // Run only the upper station at 15 m³/s for 24 h, then keep it off.
    let case = fixture("submerged_cascade");
    let problem = SchedulingProblem::new(&case).unwrap();
    let run = |q: f64| {
        let s = problem
            .reconstruct(&Controls {
                head_guess: None,
                reserve_capacity: None,
                commitment: vec![vec![q > 0.; 24], vec![false; 24]],
                unit_flow: vec![vec![q; 24], vec![0.; 24]],
                river_withdrawal: vec![],
                river_opening: vec![],
                tunnel_opening: vec![],
            })
            .unwrap();
        assert!(s.validation.feasible, "{:?}", s.validation);
        check_water(&case, &s).unwrap();
        problem.objective_components(&s).unwrap().reservoir_value
    };
    let moved = 15. * 3600. * 24.;
    let difference = run(15.) - run(0.);
    assert!((difference - moved * (0.0015 - 0.0045)).abs() < 1e-6);
}

#[test]
fn a_delayed_release_splits_into_arrivals_and_transit_inventory() {
    // 8 m³/s released for the 6 h before the horizon with a uniform 0-2 h
    // travel time leaves 8 · 3600 · 1 m³ in transit at t = 0; a constant
    // 10 m³/s leaves 10 · 3600 · 1 m³ in transit at the end.
    let case = fixture("dispersed_reach");
    let problem = SchedulingProblem::new(&case).unwrap();
    let s = problem
        .reconstruct(&Controls {
            head_guess: None,
            reserve_capacity: None,
            commitment: vec![vec![false; 24]],
            unit_flow: vec![vec![0.; 24]],
            river_withdrawal: vec![vec![10.; 24]],
            river_opening: vec![vec![1.; 24]],
            tunnel_opening: vec![],
        })
        .unwrap();
    assert!(s.validation.feasible, "{:?}", s.validation);
    assert!((s.river_storage[0][0] - 28_800.).abs() < 1e-6);
    assert!((s.river_storage[0].last().unwrap() - 36_000.).abs() < 1e-6);
    let arrived: f64 = s.river_arrival_volume[0].iter().sum();
    assert!((arrived - (28_800. + 10. * 3600. * 24. - 36_000.)).abs() < 1e-6);
    check_water(&case, &s).unwrap();

    // Removing a release, or routing it to the wrong reservoir, fails the check.
    let mut missing = s.clone();
    missing.river_withdrawal[0].iter_mut().for_each(|q| *q = 0.);
    assert!(check_water(&case, &missing).is_err());
    let mut misrouted = case.clone();
    misrouted.system.rivers[0].target = "Lake".into();
    assert!(check_water(&misrouted, &s).is_err());
}
