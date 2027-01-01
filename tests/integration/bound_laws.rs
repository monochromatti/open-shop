//! Cases of a few hours with one physical law each that decides the income. The bound can
//! only reach the small gap if it approaches that law as closely as one likes.

use crate::support::*;
use serde_json::{Value, json};
use straum::*;

/// Largest relative gap. A bound that misses a law here stayed at 1.5 to 540 times this.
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
    closes_to(case, GAP);
}

fn closes_to(case: Value, gap: f64) {
    let case: ScheduleCase = serde_json::from_value(case).unwrap();
    let problem = Problem::new(&case).unwrap();
    let result = problem.solve(&with_gap(gap)).unwrap().reached(gap);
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

#[test]
fn a_turbine_passes_more_at_a_greater_head() {
    let mut case = plant_behind_a_tunnel();
    let units = &mut case["system"]["units"];
    let curve = json!({ "x": [5., 15., 24., 34.], "y": [0.74, 0.87, 0.91, 0.86] });
    let flow =
        [[8., 14.], [10., 22.], [12., 30.]].map(|[min, max]| json!({ "min": min, "max": max }));
    units[0]["efficiency"] = json!({
        "kind": "table", "heads": [110., 130., 150.], "curves": [curve, curve, curve],
        "flow": flow
    });
    units[0]["head"] = json!({ "min": 110., "max": 150. });
    units[1]["flow"]["max"] = json!(8.);
    closes(case);
}

/// The level falls by metres in an hour, and the units keep their limits at both ends.
#[test]
fn a_rating_limits_the_power_throughout_a_step() {
    let mut case = plant_behind_a_tunnel();
    let system = &mut case["system"];
    system["reservoirs"][0] = storage("High", 1e5, 2e5, [300., 1.5e-4], 0.005);
    system["reservoirs"][0]["inflow"] = json!(25.);
    system["units"][0]["power"]["max"] = json!(22.);
    system["units"][1]["power"]["max"] = json!(11.);
    closes(case);
}

#[test]
fn a_least_level_holds_at_a_junction_between_two_lakes() {
    let mut case = plant_behind_a_tunnel();
    let side = storage("Side", 1.2e6, 2e6, [298., 1e-5], 0.008);
    push(&mut case["system"]["reservoirs"], side);
    let tunnel = json!({
        "name": "Side tunnel", "source": "Side", "target": "Fork", "capacity": 60.,
        "passage": [{ "kind": "loss", "factor": 0.02 }]
    });
    push(&mut case["system"]["tunnels"], tunnel);
    case["limits"] = json!([{ "name": "Level", "quantity": { "level": "Fork" }, "min": 309. }]);
    closes(case);
}

/// Water reaches the lower lake in waves within a step, and lifts its level by metres. A
/// bound with the waves only estimated stayed at 1.5 times this gap.
#[test]
fn water_arrives_at_the_level_of_its_moment() {
    let mut case = plant_behind_a_tunnel();
    let system = &mut case["system"];
    system["reservoirs"] = json!([
        storage("High", 6e4, 1.2e5, [300., 2e-4], 0.006),
        storage("Up", 1e6, 2e6, [420., 1e-5], 0.012)
    ]);
    system["reservoirs"][0]["level"]["curvature"] = json!(-4e-10);
    system["reservoirs"][1]["level"]["curvature"] = json!(-1e-12);
    push(
        &mut system["boundaries"],
        json!({ "name": "Tail", "head": 325. }),
    );
    let plant = json!({
        "name": "Upper", "source": "Up", "target": "Tail", "discharge_river": "River"
    });
    push(&mut system["plants"], plant);
    push(&mut system["units"], unit("Top", "Upper", [6., 25.], 22.));
    let curves = [[0., 1.2], [15., 0.6], [40., 0.2]].map(|[flow, first]| {
        json!({
            "reference_flow": flow, "edges": [first, first + 0.3, first + 0.9],
            "weights": [0.5, 0.5]
        })
    });
    system["rivers"] = json!([{
        "name": "River", "source": "Out", "target": "High", "capacity": 40.,
        "transport": { "kind": "distributed", "curves": curves },
        "history": { "times": [-3., 0.], "values": [8.] }
    }]);
    closes_to(case, 1.5e-4);
}

/// A lake whose level hardly changes. Otherwise the schedule keeps a margin for the heads
/// within a step where a reserve depends on them.
fn steady_lake() -> Value {
    storage("High", 1.2e6, 2e6, [311.9, 1e-7], 0.008)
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
