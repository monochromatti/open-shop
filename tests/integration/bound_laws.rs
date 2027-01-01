//! Cases of a few hours with one physical law each that decides the income. The bound can
//! only reach the small gap if it approaches that law as closely as one likes.

use crate::support::*;
use serde_json::{Value, json};
use straum::*;

/// Largest relative gap. A bound that misses a law here stayed at 3.6 to 540 times this.
const GAP: f64 = 1e-3;

fn unit(name: &str, plant: &str, flow: [f64; 2], best: f64) -> Value {
    json!({
        "name": name, "plant": plant,
        "flow": { "min": flow[0], "max": flow[1] },
        "power": { "min": 1., "max": 60. },
        "head": { "min": 20., "max": 250. },
        "efficiency": {
            "kind": "quadratic", "peak": 0.92, "best_flow": best, "flow_curvature": 0.0006
        },
        "switching": { "startup_cost": 20. },
        "history": { "on": { "times": [-1., 0.], "values": [0] } }
    })
}

fn storage(name: &str, initial: f64, max: f64, level: [f64; 2], value: f64) -> Value {
    json!({
        "name": name, "initial_storage": initial, "water_value": value, "inflow": 5.,
        "storage": { "min": 0., "max": max },
        "level": {
            "kind": "polynomial", "reference_volume": 0., "elevation": level[0],
            "slope": level[1], "curvature": 0.
        }
    })
}

/// Two units behind a tunnel from a lake to a junction, and a fjord below.
fn plant_behind_a_tunnel() -> Value {
    json!({
        "grid": [0., 1., 2., 3., 4.],
        "prices": { "times": [0., 1., 2., 3.], "values": [20., 34., 27., 40.] },
        "system": {
            "reservoirs": [storage("High", 1.2e6, 2e6, [300., 1e-5], 0.008)],
            "boundaries": [{ "name": "Fjord", "head": 180. }],
            "tunnels": [{
                "name": "Tunnel", "source": "High", "target": "Fork", "capacity": 60.,
                "passage": [{ "kind": "loss", "factor": 0.006 }]
            }],
            "plants": [{ "name": "Station", "source": "Fork", "target": "Fjord" }],
            "units": [
                unit("Large", "Station", [8., 30.], 22.),
                unit("Small", "Station", [5., 16.], 12.)
            ]
        }
    })
}

fn push(list: &mut Value, value: Value) {
    list.as_array_mut().unwrap().push(value);
}

/// The same with a lower lake, from which a pump lifts water when it is cheap.
fn pumped_storage() -> Value {
    let mut case = plant_behind_a_tunnel();
    let system = &mut case["system"];
    let low = storage("Low", 3e5, 1e6, [170., 2e-5], 0.005);
    push(&mut system["reservoirs"], low);
    system["plants"][0]["target"] = json!("Low");
    let plant = json!({ "name": "Pumping", "source": "Low", "target": "High" });
    push(&mut system["plants"], plant);
    let mut pump = unit("Pump", "Pumping", [5., 20.], 14.);
    pump["mode"] = json!("pump");
    push(&mut system["units"], pump);
    case["prices"]["values"] = json!([5., 40., 3., 60.]);
    case
}

fn closes(case: Value) {
    let case: ScheduleCase = serde_json::from_value(case).unwrap();
    let problem = Problem::new(&case).unwrap();
    let result = problem.solve(&with_gap(GAP)).unwrap().reached(GAP);
    let bound = &result.bound;
    assert!(bound.upper_bound >= bound.gap.unwrap().objective - 1e-6);
}

#[test]
fn the_level_behind_the_machines_rises_with_their_discharge() {
    let mut case = plant_behind_a_tunnel();
    case["system"]["plants"][0]["outlet"] = json!([{ "kind": "loss", "factor": 0.03 }]);
    closes(case);
}

#[test]
fn a_pump_takes_the_power_that_lifts_the_water() {
    closes(pumped_storage());
}

#[test]
fn a_pump_takes_no_more_power_when_it_is_paid_to() {
    let mut case = pumped_storage();
    case["prices"]["values"] = json!([-60., 40., -30., 60.]);
    closes(case);
}

#[test]
fn a_pump_lifts_water_to_the_head_of_a_junction() {
    let mut case = pumped_storage();
    let system = &mut case["system"];
    system["plants"][1]["target"] = json!("Mid");
    let tunnel = json!({
        "name": "Riser", "source": "Mid", "target": "High", "capacity": 40.,
        "passage": [{ "kind": "loss", "factor": 0.02 }]
    });
    push(&mut system["tunnels"], tunnel);
    closes(case);
}

#[test]
fn a_least_level_at_a_junction_limits_the_discharge() {
    let mut case = plant_behind_a_tunnel();
    case["limits"] = json!([{ "name": "Level", "quantity": { "level": "Fork" }, "min": 303. }]);
    closes(case);
}

#[test]
fn a_pump_of_fixed_speed_lifts_the_discharge_of_its_head() {
    let mut case = pumped_storage();
    case["system"]["reservoirs"][0]["level"]["slope"] = json!(2e-5);
    case["system"]["units"][2]["pump_characteristic"] = json!({
        "heads": [20., 135., 170., 250.], "discharge": [20., 15., 10., 5.],
        "efficiency": [0.84, 0.9, 0.82, 0.7]
    });
    closes(case);
}

/// A lake whose level hardly changes. Otherwise the schedule keeps a margin for the heads
/// within a step where a limit depends on them.
fn steady_lake() -> Value {
    storage("High", 1.2e6, 2e6, [311.9, 1e-7], 0.008)
}

#[test]
fn a_turbine_passes_more_at_a_greater_head() {
    let mut case = plant_behind_a_tunnel();
    let system = &mut case["system"];
    system["reservoirs"][0] = steady_lake();
    let curve = json!({ "x": [5., 15., 24., 34.], "y": [0.74, 0.87, 0.91, 0.86] });
    let flow =
        [[8., 14.], [10., 22.], [12., 30.]].map(|[min, max]| json!({ "min": min, "max": max }));
    system["units"][0]["efficiency"] = json!({
        "kind": "table", "heads": [110., 130., 150.], "curves": [curve, curve, curve],
        "flow": flow
    });
    system["units"][0]["head"] = json!({ "min": 110., "max": 150. });
    closes(case);
}

#[test]
fn reserves_are_the_power_of_other_discharges() {
    for [up, down] in [[18., 9.], [40., 0.], [0., 30.]] {
        let mut case = plant_behind_a_tunnel();
        case["system"]["reservoirs"][0] = steady_lake();
        case["reserve_groups"] = json!([{
            "name": "Spinning", "units": ["Large", "Small"], "response_hours": 0.25,
            "up_price": up, "down_price": down, "up_max": 20., "down_max": 20.
        }]);
        closes(case);
    }
}
