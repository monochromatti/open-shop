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
| `optimization` | Discrete proposals, nonlinear dispatch equations and native solver adapters. |
| `optimization/bound` | Master equations, hydraulic envelopes, spatial refinement and SCIP solution extraction. |
| `schedule` | Public planning session, solver sequencing, reconstruction, time refinement and continuation. |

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
