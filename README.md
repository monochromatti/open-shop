# OpenSHOP

OpenSHOP is a Rust library for scheduling hydropower on connected watercourses.
Given electricity prices, inflows, and operating limits, it chooses when units
run, how much water to release, and where to set gates. The objective includes
the value of generation and the water left at the end of the horizon.

## Quick start

From a checkout, run the bundled watercourse example. Nix supplies Rust, SCIP,
and PIQP.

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
libclang.

## How OpenSHOP solves the problem

1. **A search tree chooses the discrete decisions.** SCIP branches on which
   units run, which listed gate positions are used and which rivers flow.
   A linear relaxation bounds the income below each branch. It balances
   water and energy, including tunnel friction, falling reservoir levels
   and turbine efficiency, and is tightened wherever its solution violates
   a physical law.
2. **Structure-exploiting SQP solves the nonlinear dispatch.** For each
   complete plan, the discrete choices are fixed. A trust-region sequential quadratic
   programming solver eliminates fixed variables and local sparse equalities
   (collapsing intermediate river-transport chains onto coarse flow variables),
   and solves sparse quadratic subproblems with PIQP. Every step is replaced by
   a simulation of its controls, so all points it compares are physical
   trajectories. One loop raises income and restores operating limits. First
   derivatives are exact; each physical law contributes the positive
   semidefinite part of its exact second derivative, which keeps every
   subproblem convex. It adjusts continuous discharges,
   reservoir volumes, and hydraulic heads under the nonlinear equations for
   tunnel pressure losses, river routing, and turbine production, adding fine
   pressure observations when reconstruction exposes a violated limit.
3. **OpenSHOP checks the schedule and continues the search.** It reconstructs
   the hydraulics independently and replays the same controls on finer time
   grids. Refinement adds steps where the hydraulics need them, without
   shortening the operator's decision intervals. A schedule must meet the
   physical and operating limits and the replay tolerances. The best verified
   income tells the search which branches can still improve on it.

To require a numerical objective gap before saving a schedule, call
`problem.solve_with_gap(&options, 0.05)?` for a 5% target. The solver
compares a verified physical schedule with a case-wide upper bound on
the same hydraulic grid. Use `objective_bound` to evaluate an existing
schedule separately. See the [guide](docs/guide.md#objective-bounds)
and [benchmark results](docs/solver-experiments.md).

## Further work

See the [research backlog](TODO.md) for transport accuracy, short-budget
reliability, and tighter objective bounds.

[Model and methods paper](paper/paper.pdf) ·
[Tokke–Vinje example](examples/tokke_vinje/README.md) ·
[Contributing](CONTRIBUTING.md) ·
[MIT license](LICENSE)
