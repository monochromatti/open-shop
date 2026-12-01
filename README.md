# OpenSHOP

OpenSHOP is a Rust library for nonlinear hydropower scheduling on connected
watercourses. It chooses unit commitments, discharges and gate positions to
maximize the value of generation and stored water under hydraulic and operating
constraints.

## Run an example

The Nix development shell supplies the pinned Rust toolchain, SCIP and Ipopt.

```sh
nix develop
cargo run --release -p openshop --example reservoir
cargo run --release -p openshop --example schedule -- crates/openshop/examples/data/tabulated_cascade.json 10
```

The second example reads a watercourse in JSON and writes a schedule to standard
output. Its last argument is the solve allowance in seconds. The
[Tokke–Vinje importer](examples/tokke_vinje/README.md) prepares a larger case
from the public watercourse dataset.

## Use the library

With a `ScheduleCase` assembled from native Rust objects or deserialized with
Serde, prepare and solve the problem:

```rust
use openshop::{Error, Schedule, ScheduleCase, SchedulingProblem, SolveOptions};

fn schedule(case: &ScheduleCase) -> Result<Schedule, Error> {
    let mut problem = SchedulingProblem::new(case)?;
    problem.solve(&SolveOptions {
        time_limit: 60.0,
        ..SolveOptions::default()
    })
}
```

Check `schedule.validation.feasible` before using the schedule. For a solve,
this means the schedule passed the physical equations and operating restrictions
on its grid and an independent replay on a finer grid. A time-limited solve may
return a trial schedule that fails those checks.

The [user guide](docs/rust.md) covers input objects, physical units, time grids,
reconstruction, restarts and operating restrictions. The
[paper](paper/paper.pdf) gives the model equations and solution methods.

## Model scope

OpenSHOP schedules a deterministic horizon with measured storage and turbine
curves, generating and pumping units, pressure networks, finite gate choices,
and river travel times and junctions. It handles operating histories, ramps,
environmental limits, priced targets and spinning reserve capacity. SCIP proposes discrete decisions and
Ipopt solves nonlinear dispatch. The commitment search can revise earlier
decisions.

The current solver reports feasible schedules and their objective values.
It can also bound the remaining improvement on a stated grid using linear
hydraulic bounds and a coupled nonlinear search. See the
[implementation backlog](TODO.md) for the remaining work toward full replacement
coverage.

See [CONTRIBUTING.md](CONTRIBUTING.md) for tests and development commands.
