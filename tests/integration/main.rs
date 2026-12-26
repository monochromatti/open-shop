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
