# OpenSHOP

OpenSHOP is a Rust library for scheduling hydropower on connected watercourses.
Given electricity prices, inflows, and operating limits, it chooses when units
run, how much water to release, and where to set gates. The objective includes
the value of generation and the water left at the end of the horizon.

## Quick start

From a checkout, run the bundled watercourse example. Nix supplies Rust, SCIP,
and Ipopt.

```sh
nix develop -c cargo run --release -p openshop --example schedule
```

The example writes a JSON schedule. To use your own input, add
`-- case.json 60` for a 60-second solve allowance. For native Rust
construction, see the [reservoir example](crates/openshop/examples/reservoir.rs).

In Rust, create a `SchedulingProblem` from a `ScheduleCase` and call
`solve`. Check `schedule.validation.feasible` before using the result.
The same problem can accept updated forecasts, advance through executed
intervals, and be saved and restored with Serde. [Rust user guide](docs/rust.md)

## How OpenSHOP solves the problem

1. **SCIP proposes discrete decisions.** It solves a
   mixed-integer linear model for choices such as which units run and which
   discrete gate positions to use. The model balances water and uses linear
   approximations for relationships such as head-dependent generation and
   flow-dependent river travel.
2. **Ipopt solves the nonlinear dispatch.** For each proposal, the discrete
   choices are fixed. Ipopt adjusts continuous quantities such as discharges,
   reservoir volumes, and hydraulic heads under the nonlinear equations for
   tunnel pressure losses, river routing, and turbine production.
3. **OpenSHOP checks the schedule and continues the search.** It reconstructs
   the hydraulics independently and replays the same controls on finer time
   grids. A schedule must meet the physical and operating limits and the
   replay tolerances. Later SCIP proposals can change the discrete choices,
   and OpenSHOP keeps the best verified schedule it finds.

For an optimality gap, call `objective_bound` separately. SCIP computes a
numerical upper bound from a linear relaxation and can tighten it with a
nonlinear search. The gap compares the bound with the verified schedule's
value on the same grids. [Objective bounds](docs/rust.md#objective-bounds)

[Model and methods paper](paper/paper.pdf) ·
[Tokke–Vinje example](examples/tokke_vinje/README.md) ·
[Contributing](CONTRIBUTING.md) ·
[MIT license](LICENSE)
