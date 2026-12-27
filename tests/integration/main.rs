//! Tests of the public API, one module per physical topic. They share one
//! executable because linking the native solvers for each file is slow.

mod boundary_levels;
mod commitment_search;
mod finer_steps;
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
mod ponds;
mod priced_limits;
mod readings;
mod reserve_products;
mod reserves;
mod river_operation;
mod river_outlets;
mod river_transport;
mod river_wave;
mod rolling;
mod single_reservoir;
mod solve_report;
mod support;
mod tailrace;
mod terminal_values;
mod tunnel_capacity;
mod tunnel_gates;
mod tunnel_outfalls;
