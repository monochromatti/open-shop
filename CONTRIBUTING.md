# Contributing

Run every check of CI except the Lean proofs from the repository root:

```sh
nix flake check -L --max-jobs 1
```

One check at a time leaves the timed searches of the tests enough processor time.
Nix keeps the results, so checks whose files did not change are not repeated.
It only sees files that git tracks. Each check compiles the crate anew. While
editing, build incrementally instead:

```sh
nix develop
cargo clippy --workspace --all-targets -- -D warnings
cargo nextest run -p straum
cargo run -p straum --example reservoir
cargo run -p straum --example schedule -- examples/data/tabulated_cascade.json
```

`nix fmt` formats the Rust, Python, Nix and TOML files. The flake check runs the
same formatters and fails if a file would change.

For the Python package, continue in the same shell:

```sh
cd python && uv sync && . .venv/bin/activate
maturin develop
ruff check && ty check && pytest
```

Integration tests share one executable, `tests/integration`. Add a new file
there as a module in `main.rs`. `support.rs` holds the common lakes, rivers and
checks, so that a test states only the values it depends on. A test of the
public API belongs there. Tests stay in `src` when they need private items.
Give each test one behavior that no other test covers, and compare with a value
worked out by hand, a conservation law or an independent calculation. Keep
horizons short. A solve ends when it closes its gap, so request a gap that the
case can reach and leave the time limit at its default. A tight limit does not
make such a test faster, but lets it fail on a slower machine.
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
| `optimization` | Linear master, nonlinear dispatch equations and native solver adapters. |
| `optimization/bound` | Commitment search and objective bounds: conserved energy, power planes, gate positions, dual pricing and coupled hydraulics. |
| `schedule` | Public planning session, solver sequencing, reconstruction, time refinement and continuation. |

Each optimization model states its variables, objective and constraint
families in its module header. The commitment search starts from the linear
master in `optimization/master.rs` (storage, flows, routing, water balance,
commitment, reserves and operating rows). `optimization/bound` adds the
energy balance and gate positions, and coupled hydraulics when bounding a
supplied schedule. The nonlinear
dispatch in `optimization/dispatch.rs` states the exact laws. A builder
declares variables, then calls one method per family in the order of the
header. Add a linear restriction to the master, and write other equations
in the header of their model with a method next to the related family.

The numerical core receives a prepared immutable model, not the planning
session or its saved controls. Remeshing shares the operating-grid data and
rebuilds only the mesh-dependent equations. Take accuracies from
`numerics/accuracy.rs`, which derives them from the permitted excess over a
physical limit and from the requested gap in income. Solver coordinates are converted
at the optimization boundary; JSON and file access stay in the examples.

Before merging a change to code that builds or solves the optimization models,
decide what it should do to them:

- **Same problems.** A refactor, a renaming or faster model preparation must
  give identical output. Run `scripts/compare_problems.py` against `main`, see
  [comparing solver problems](docs/testing.md#comparing-solver-problems). Even
  a changed order of rows or of additions counts as a difference, since it
  changes the path of the solver. Undo it, or explain it in the pull request.
- **Other problems or another solver path.** A new restriction, tolerance,
  setting or solver version changes the output by intention. The comparison then
  only shows that nothing else changed. Judge the change by
  [benchmarks](docs/testing.md#comparing-solvers).

A change to the plan search itself needs benchmarks in either case, because the
comparison does not run the search.

Test equations and public behavior, not private layout. For stress testing,
see [optimization campaigns](docs/testing.md). Keep long runs outside CI.
The [proof project](formal/README.md) checks mathematical identities in
Lean. Run `nix develop .#paper -c make -C paper` when changing the formulation.
Update the [user guide](docs/guide.md) when the API or result semantics change,
and [Describing a watercourse](docs/watercourse.md) when inputs do.

For data import changes, run the [Tokke–Vinje tests](examples/tokke_vinje/README.md).
Keep upstream data external and respect its redistribution terms.
