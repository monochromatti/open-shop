//! Tests of the public API, one module per physical topic. They share one
//! executable because linking the native solvers for each file is slow.

mod flow_costs;
mod flow_requirements;
mod gate_interlocks;
mod head_limits;
mod hydraulics;
mod inflow_values;
mod level_windows;
mod machines;
mod objective_bound;
mod operating_series;
mod parity_fixtures;
mod partly_full_tunnels;
mod reserve_products;
mod reserves;
mod river_laws;
mod river_operation;
mod river_transport;
mod river_wave;
mod rolling;
mod soft_constraints;
mod solve_report;
mod tailrace;
mod terminal_values;
mod tunnel_gates;
mod tunnel_mouths;
mod tunnel_outfalls;
