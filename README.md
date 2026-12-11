# OpenSHOP

OpenSHOP is a Rust library for scheduling hydropower on connected watercourses.
Given electricity prices, inflows, and operating limits, it chooses when units
run, how much water to release, and where to set gates. The objective includes
the value of generation and the water left at the end of the horizon.

## Quick start

From a checkout, run the bundled watercourse example. Nix supplies Rust, SCIP,
PIQP, and Ipopt (used by comparison tests).

```sh
nix develop -c cargo run --release -p openshop --example schedule
```

The example writes a JSON schedule. To use your own input, add
`-- case.json 60` for a 60-second solve allowance. For native Rust
construction, see the [reservoir example](examples/reservoir.rs).

In Rust, prepare a `ScheduleCase` and solve it:

```rust,ignore
let mut problem = openshop::SchedulingProblem::new(&case)?;
let schedule = problem.solve(&openshop::SolveOptions::default())?;
```

Check `schedule.validation.feasible` before using the result.
The same problem can accept updated forecasts, advance through executed
intervals, and be saved and restored with Serde. [Rust user guide](docs/guide.md)

Outside Nix, building requires Rust 1.98 or newer, PIQP (`libpiqpc`), SCIP, and
libclang (Ipopt is only required for test comparisons).

## How OpenSHOP solves the problem

1. **SCIP proposes discrete decisions.** It solves a
   mixed-integer linear model for choices such as which units run and which
   discrete gate positions to use. The model balances water and uses linear
   approximations for relationships such as head-dependent generation and
   flow-dependent river travel.
2. **Structure-exploiting SQP solves the nonlinear dispatch.** For each
   proposal, the discrete choices are fixed. A trust-region sequential quadratic
   programming solver eliminates fixed variables and local sparse equalities
   (collapsing intermediate river-transport chains onto coarse flow variables),
   solves the reduced convex quadratic subproblems with sparse PIQP, and
   recovers full Karush–Kuhn–Tucker multipliers under exact sparse first and
   second derivatives. It adjusts continuous discharges, reservoir volumes, and
   hydraulic heads under the nonlinear equations for tunnel pressure losses,
   river routing, and turbine production, adding fine pressure observations when
   reconstruction exposes a violated limit.
3. **OpenSHOP checks the schedule and continues the search.** It reconstructs
   the hydraulics independently and replays the same controls on finer time
   grids. Refinement adds steps where the hydraulics need them, without
   shortening the operator's decision intervals. A schedule must meet the
   physical and operating limits and the replay tolerances. Later proposals
   can change the discrete choices; OpenSHOP retains the best verified schedule.

For an optimality gap, call `objective_bound` separately. SCIP computes a
numerical upper bound from a linear relaxation and can tighten it with a
nonlinear search on a common refinement of the hydraulic grids. The gap
compares the bound with the reconstructed schedule on that common grid;
it is not a bound for a different discretization. [Objective bounds](docs/guide.md#objective-bounds)

## Further work

See the [research backlog](TODO.md) for transport accuracy, short-budget
reliability, and tighter objective bounds.

[Model and methods paper](paper/paper.pdf) ·
[Tokke–Vinje example](examples/tokke_vinje/README.md) ·
[Contributing](CONTRIBUTING.md) ·
[MIT license](LICENSE)
