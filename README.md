<h1><img src="docs/images/straum.svg" alt="Straum" width="400"></h1>

Straum is a Rust library for fast hydropower scheduling with nonlinear hydraulics.
Given electricity prices, inflows, and operating limits, it chooses when units
run, how much water to release, and where to set gates. The objective includes
the value of generation and the water left at the end of the horizon.

## Quick start

From a checkout, run the bundled watercourse example. Nix supplies Rust and
SCIP.

```sh
nix develop -c cargo run --release -p straum --example schedule
```

The example writes a JSON schedule. To use your own input, add
`-- case.json 60` for a 60-second solve allowance. For native Rust
construction, see the [reservoir example](examples/reservoir.rs).

In Rust, prepare a `ScheduleCase` and solve it:

```rust,ignore
let problem = straum::Problem::new(&case)?;
let solution = problem.solve(&straum::SolveOptions::default())?;
println!("{}", solution.schedule.objective);
```

A returned schedule has already passed independent reconstruction and finer
replay. A search that finds none returns an error that tells what its nearest
attempt breaks. To plan again for a new forecast or the rest of the horizon,
start the next search from the earlier schedule. See the
[Rust user guide](docs/guide.md) and [Describing a watercourse](docs/watercourse.md).

When later prices and inflows are uncertain, `value_future` computes what the water left
tonight is worth, from percentile or ensemble forecasts and an archive of earlier ones. See
[uncertain days ahead](docs/watercourse.md#uncertain-days-ahead).

A typed Python API is in `python/`. See its [guide and design](docs/python-api.md).

Outside Nix, building requires Rust 1.98 or newer, SCIP and libclang.

## How Straum solves the problem

1. **A search tree chooses the discrete decisions.** SCIP branches on which
   units run, which listed gate positions are used and which rivers flow.
   A linear relaxation bounds the income below each branch. It balances
   water and energy, including tunnel friction, falling reservoir levels
   and turbine efficiency, and is tightened wherever its solution violates
   a physical law.
2. **Nonlinear dispatch optimizes the amounts.** With the on/off plan fixed, a
   sequential quadratic programming method chooses flows, reservoir volumes
   and gate openings under the full equations for tunnel friction, river
   routing and turbine output. Every point it compares is a simulation, and
   one loop raises income and restores operating limits. The
   [dispatch rules](docs/dispatch-rules.md) state what it guarantees.
3. **Straum checks the schedule and continues the search.** It reconstructs
   the hydraulics independently and replays the same controls on finer time
   grids. Refinement adds steps where the hydraulics need them, without
   shortening the operator's decision intervals. A schedule must meet the
   physical and operating limits and the replay tolerances. The best verified
   income tells the search which branches can still improve on it.

To seek a numerical objective gap, set `max_relative_gap: Some(0.05)` in
`SolveOptions` for a 5% target. The solver
compares a verified physical schedule with a case-wide upper bound on
the same hydraulic grid. Use `objective_bound` to evaluate an existing
schedule separately. See the [guide](docs/guide.md#objective-bounds)
and [benchmark results](docs/solver-experiments.md).

## Further work

See the [research backlog](TODO.md) for tighter objective bounds, short-budget
reliability, and reserve products.

[Model and methods paper](paper/paper.pdf) ·
[Tokke–Vinje example](examples/tokke_vinje/README.md) ·
[Contributing](CONTRIBUTING.md) ·
[MIT license](LICENSE)
