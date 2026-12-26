//! Tests of the public API, one module per physical topic. They share one
//! executable because linking the native solvers for each file is slow.

mod boundary_levels;
mod flow_costs;
mod flow_limits;
mod gate_interlocks;
mod head_limits;
mod hydraulics;
mod inflow_values;
mod level_windows;
mod machines;
mod objective_bound;
mod operating_series;
mod parity_fixtures;
mod passages;

mod priced_limits;
mod reserve_products;
mod reserves;
mod river_operation;
mod river_outlets;
mod river_transport;
mod river_wave;
mod rolling;
mod solve_report;
mod tailrace;
mod terminal_values;
mod tunnel_gates;
mod tunnel_outfalls;

/// Let the water of river `r` fall into it from its reservoir through a passage.
fn let_fall(case: &mut openshop::ScheduleCase, r: usize, elements: Vec<openshop::Element>) {
    let river = &mut case.system.rivers[r];
    let source = std::mem::replace(&mut river.source, format!("Below {}", river.name));
    let (name, passage) = (
        format!("Into {}", river.name),
        openshop::Passage::new(elements),
    );
    let tunnel =
        openshop::Tunnel::with_passage(name, source, river.name.clone(), river.capacity, passage);
    case.system.tunnels.push(tunnel);
}

/// Give a reservoir one inflow (m³/s) for each operating interval.
fn set_inflow(case: &mut openshop::ScheduleCase, name: &str, rates: Vec<f64>) {
    let mut lakes = case.system.reservoirs.iter_mut();
    let lake = lakes.find(|r| r.name == name).unwrap();
    lake.inflow = openshop::Series::on_grid(&case.grid, rates);
}

/// Raise the inflow of a reservoir by `extra` m³/s in one operating interval.
fn add_inflow(case: &mut openshop::ScheduleCase, name: &str, interval: usize, extra: f64) {
    let lake = case.system.reservoirs.iter().find(|r| r.name == name);
    let inflow = &lake.unwrap().inflow;
    let hours = &case.grid[..case.grid.len() - 1];
    let mut rates: Vec<_> = hours.iter().map(|&t| inflow.at(t).unwrap()).collect();
    rates[interval] += extra;
    set_inflow(case, name, rates);
}

/// Keep a unit running, or stopped, throughout.
fn held(unit: &str, on: bool) -> openshop::Limit {
    let limit = openshop::Limit::new(format!("{unit} state"), openshop::Quantity::running(unit));
    limit.equal(f64::from(on))
}

/// Prescribe the state of a unit in each interval.
fn prescribe(case: &mut openshop::ScheduleCase, unit: &str, on: Vec<bool>) {
    let states = on.into_iter().map(f64::from).collect();
    let mut limit = held(unit, true);
    limit = limit.equal(openshop::Series::on_grid(&case.grid, states));
    case.limits.retain(|l| l.name != limit.name);
    case.limits.push(limit);
}

/// Leave the states of all units to the search.
fn free_units(case: &mut openshop::ScheduleCase) {
    case.limits.retain(|l| !l.name.ends_with(" state"));
}

/// Replace all limits but the prescribed states of units, which come last.
fn set_limits(case: &mut openshop::ScheduleCase, limits: Vec<openshop::Limit>) {
    let states = std::mem::replace(&mut case.limits, limits);
    let states = states.into_iter().filter(|l| l.name.ends_with(" state"));
    case.limits.extend(states);
}
