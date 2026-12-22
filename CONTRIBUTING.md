# Contributing

Run the checks from the repository root:

```sh
nix develop
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo nextest run -p openshop
cargo run -p openshop --example reservoir
cargo run -p openshop --example schedule -- examples/data/tabulated_cascade.json
```

Integration tests share one executable, `tests/integration`. Add a new file
there as a module in `main.rs`. Keep horizons and time limits as short as the
tested property allows: a solve that cannot close its gap runs until its limit.
CI runs these checks on Linux only, so run them locally when a change could
behave differently on macOS.

## Library structure

The public Rust API is re-exported from `lib.rs`. The implementation is under
`src`:

| Module | Responsibility |
| --- | --- |
| `model` | Input data, validation, topology and prepared time partitions. |
| `numerics` | Sparse affine forms, interpolation and time-grid arithmetic. |
| `hydraulics`, `river` | Physical equations, implicit pressure steps and conservative transport. |
| `operation`, `reserves` | Operating restrictions and reserve activation equations. |
| `economics` | Water value and economic accounting. |
| `optimization` | Linear master, discrete proposals, nonlinear dispatch equations and native solver adapters. |
| `optimization/bound` | Objective bounds: power envelopes, dual pricing, coupled hydraulics for spatial search and control extraction. |
| `schedule` | Public planning session, solver sequencing, reconstruction, time refinement and continuation. |

Each optimization model states its variables, objective and constraint
families in its module header. Both integer models start from the linear
master in `optimization/master.rs` (storage, flows, routing, water balance,
commitment, reserves and operating rows). The proposal in
`optimization/proposal/model.rs` adds discrete gate and river choices and
linearizations at a reference; the bound in `optimization/bound` adds
envelopes and, for spatial search, the coupled hydraulics. The nonlinear
dispatch in `optimization/dispatch.rs` states the exact laws. A builder
declares variables, then calls one method per family in the order of the
header. To add a restriction to both integer models, add it to the master;
otherwise write its equation in the model's header and add a method next to
the related family.

The numerical core receives a prepared immutable model, not the planning
session or its saved controls. Remeshing shares the operating-grid data and
rebuilds only the mesh-dependent equations. Solver coordinates are converted
at the optimization boundary; JSON and file access stay in the examples.

Test equations and public behavior, not private layout. For stress testing,
see [optimization campaigns](docs/testing.md). Keep long runs outside CI.
The [proof project](formal/README.md) checks mathematical identities in
Lean. Run `nix develop .#paper -c make -C paper` when changing the formulation.
Update the [user guide](docs/guide.md) when input or result semantics change.

For data import changes, run the [Tokke–Vinje tests](examples/tokke_vinje/README.md).
Keep upstream data external and respect its redistribution terms.
