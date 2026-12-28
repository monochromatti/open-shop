//! Tunnels with crests at their mouths that run dry or reach their capacity.
use crate::support::*;
use straum::*;

/// A polynomial lake for a JSON case.
fn lake_json(
    name: &str,
    [elevation, slope]: [f64; 2],
    max: f64,
    initial: f64,
    water_value: f64,
    inflow: &[f64],
) -> serde_json::Value {
    let times: Vec<_> = (0..inflow.len()).collect();
    serde_json::json!({
        "name": name, "initial_storage": initial, "water_value": water_value,
        "inflow": {"times": times, "values": inflow},
        "storage": {"min": 0., "max": max},
        "level": {"kind": "polynomial", "reference_volume": 0.,
            "elevation": elevation, "slope": slope, "curvature": 0.},
    })
}

/// Friction along a tunnel, in series with a crest of width `w` at its mouths.
fn passage_json(
    [source, target]: [Option<[f64; 2]>; 2],
    loss_factor: f64,
    movable: bool,
) -> serde_json::Value {
    let mouth = |end: Option<[f64; 2]>| {
        end.map(|[floor, w]| {
            serde_json::json!({"kind": "opening", "floor": floor,
                "section": {"width": {"x": [0., 1.], "y": [w, w]}, "open_top": true}})
        })
    };
    let friction = serde_json::json!({"kind": "loss", "factor": loss_factor, "movable": movable});
    [mouth(source), Some(friction), mouth(target)]
        .into_iter()
        .flatten()
        .collect()
}

/// A pond joins a lake through a gated tunnel, and the lake and another one
/// supply two units. The gate must stay closed in the first interval.
fn assert_the_gate_stays_closed(
    lakes: [serde_json::Value; 3],
    friction: [f64; 2],
    mut link: serde_json::Value,
    units: [serde_json::Value; 2],
    prices: [f64; 3],
) {
    link["name"] = "Link".into();
    link["source"] = "Pond".into();
    link["target"] = "Lake".into();
    link["gate"] = serde_json::json!({"openings": [0., 1.]});
    let supply = |source: &str, loss_factor: f64| {
        serde_json::json!({"name": source, "source": source, "target": "Intake",
            "capacity": 60., "passage": passage_json([None; 2], loss_factor, false)})
    };
    let case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1., 2., 3.],
        "prices": {"times": [0., 1., 2.], "values": prices},
        "system": {
            "reservoirs": lakes,
            "boundaries": [{"name": "Sea", "head": 0.}],
            "tunnels": [supply("Lake", friction[0]), supply("Side", friction[1]), link],
            "plants": [{"name": "Plant", "source": "Intake", "target": "Sea"}],
            "units": units,
        },
    }))
    .unwrap();
    let options = SolveOptions::default();
    let result = SchedulingProblem::new(&case)
        .unwrap()
        .solve(&SolveOptions {
            max_relative_gap: Some(1.5),
            ..options.clone()
        })
        .unwrap()
        .reached(1.5);
    assert!(result.schedule.validation.feasible);
    assert!(result.schedule.tunnel_flow[2][0].abs() < 1e-6);
}

#[test]
fn a_gate_stays_closed_while_its_tunnel_would_exceed_its_capacity() {
    // Opening the gate would let the pond at 87 m drive 38 m³/s to the mouth at
    // 62.9 m, through a tunnel that may carry 22.4 m³/s.
    let unit = |name, flow, best_flow, flow_curvature, power, startup_cost, on| {
        serde_json::json!({
            "name": name, "plant": "Plant", "loss_factor": 0.,
            "flow": {"min": flow, "max": flow},
            "power": {"min": 0., "max": power},
            "head": {"min": 5., "max": 300.},
            "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": best_flow,
                "flow_curvature": flow_curvature, "best_head": 0., "head_curvature": 0.},
            "switching": {"startup_cost": startup_cost},
            "history": {"on": {"times": [-1., 0.], "values": [i32::from(on)]}},
        })
    };
    assert_the_gate_stays_closed(
        [
            lake_json(
                "Lake",
                [60., 1.86e-4],
                2.16e5,
                3.86e4,
                0.00947,
                &[11.2, 13.6, 9.15],
            ),
            lake_json("Side", [68.5, 5.74e-5], 1.54e5, 1.09e5, 0.00511, &[0.; 3]),
            lake_json("Pond", [59., 1.4e-4], 2.79e5, 2e5, 0.00981, &[0.; 3]),
        ],
        [0.00847, 0.0146],
        serde_json::json!({"capacity": 22.4,
            "passage": passage_json([None, Some([62.9, 10.7])], 0.0134, true)}),
        [
            unit("U0", 13.7, 13.1, 2.18e-4, 27., 183., false),
            unit("U1", 9.14, 7.03, 3.26e-3, 28.6, 153., true),
        ],
        [50.; 3],
    );
}

#[test]
fn a_gate_stays_closed_if_only_the_mean_flow_keeps_within_the_capacity() {
    // The pond starts 18 m above the lake, which drives 32 m³/s through a tunnel
    // that may carry 28.9 m³/s. It would fall fast enough for an hourly mean
    // within that limit.
    let unit = |name: &str| {
        serde_json::json!({
            "name": name, "plant": "Plant", "loss_factor": 0.00149,
            "flow": {"min": 3.37, "max": 8.87},
            "power": {"min": 0., "max": 21.5},
            "head": {"min": 5., "max": 300.},
            "efficiency": {"kind": "quadratic", "peak": 0.92, "best_flow": 8.85,
                "flow_curvature": 1.33e-3, "best_head": 0., "head_curvature": 0.},
            "switching": {"startup_cost": 41.5},
            "history": {"on": {"times": [-1., 0.], "values": [1]}},
        })
    };
    assert_the_gate_stays_closed(
        [
            lake_json(
                "Lake",
                [60., 7.16e-5],
                2.71e5,
                1.04e5,
                0.00778,
                &[8.64, 6.67, 1.25],
            ),
            lake_json("Side", [60.4, 7.01e-5], 1.34e5, 6.98e4, 0.00853, &[0.; 3]),
            lake_json("Pond", [65.7, 1.79e-4], 1.98e5, 1.12e5, 0.00136, &[0.; 3]),
        ],
        [0.0157, 0.00328],
        serde_json::json!({"capacity": 28.9,
            "passage": passage_json([Some([69.1, 10.9]), Some([59.1, 2.6])], 0.0174, true)}),
        [unit("U0"), unit("U1")],
        [6.15, 33.8, 20.7],
    );
}

#[test]
fn no_water_passes_a_dry_mouth() {
    // The mouth in the pond lies above the pond and the lake. Water in the pond is
    // worth more, so a leak from the lake would raise the income.
    let case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1., 2.],
        "prices": {"times": [0., 1.], "values": [1.77, 48.8]},
        "system": {
            "reservoirs": [
                lake_json("Lake", [60., 0.], 2.05e5, 1.77e5, 0.0046, &[1.88, 3.93]),
                lake_json("Pond", [62.7, 0.], 2.59e5, 1.09e5, 0.00897, &[0.; 2]),
            ],
            "tunnels": [{"name": "Link", "source": "Pond", "target": "Lake",
                "capacity": 10.9,
                "passage": passage_json([Some([63.9, 5.7]), Some([58.5, 11.5])], 0.028, false)}],
            "plants": [],
            "units": [],
        },
    }))
    .unwrap();
    let schedule = solve(&case);
    let inflow = 3600. * (1.88 + 3.93) * 0.0046;
    assert!((schedule.objective - inflow).abs() < 1e-6 * inflow);
}

#[test]
fn an_open_tunnel_that_must_exceed_its_capacity_leaves_no_schedule() {
    // The lake stays tens of metres above the pond, which drives far more water
    // through the crest than the tunnel may carry.
    let case: ScheduleCase = serde_json::from_value(serde_json::json!({
        "grid": [0., 1.],
        "prices": 50.,
        "system": {
            "reservoirs": [
                lake_json("Lake", [60., 1.9e-4], 2.5e5, 2.4e5, 0.003, &[10.]),
                lake_json("Pond", [62.4, 1.3e-4], 1.4e5, 7.9e3, 0.007, &[0.]),
            ],
            "boundaries": [{"name": "Sea", "head": 0.}],
            "tunnels": [
                {"name": "Supply", "source": "Lake", "target": "Intake", "capacity": 60.,
                    "passage": passage_json([None; 2], 0.005, false)},
                {"name": "Link", "source": "Pond", "target": "Lake", "capacity": 7.7,
                    "passage": passage_json([None, Some([60.3, 8.3])], 0.0049, false)},
            ],
            "plants": [{"name": "Plant", "source": "Intake", "target": "Sea"}],
            "units": [{"name": "Unit", "plant": "Plant", "flow": {"min": 5., "max": 15.},
                "power": {"min": 0., "max": 30.}, "head": {"min": 5., "max": 300.},
                "efficiency": {"kind": "quadratic", "peak": 0.9, "best_flow": 12.,
                    "flow_curvature": 0.}}],
        },
    }))
    .unwrap();
    let report = SchedulingProblem::new(&case).unwrap().solve(&with_gap(0.));
    assert!(matches!(report, Err(Error::Infeasible(_))), "{report:?}");
}
