# Contributing

Use the pinned toolchain and native solver libraries in the Nix shell.

```sh
nix develop
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo nextest run -p openshop
cargo run -p openshop --example reservoir
cargo run -p openshop --example schedule -- crates/openshop/examples/data/tabulated_cascade.json
```

CI runs the Rust checks on Ubuntu and macOS. Lean checks selected mathematical
identities separately. See the [proof project](test/formal/README.md) and run
`nix develop .#paper -c make -C paper` to rebuild the paper.

Keep equations together in numerical modules. Separate input conversion and
serialization from model preparation and repeated numerical evaluation. Document
units, array axes and numerical tolerances at public boundaries.

Test conservation, known solutions, invalid inputs and difficult cases through
public operations. For solver comparisons, record the case, decision grid,
solver version, requested allowance and actual elapsed time. Distinguish the
time to a feasible schedule from objective improvement after that point. Keep
experiment outputs outside the repository. The
[optimization campaign](docs/testing.md) runs seeded stress tests and compares
cold and warm replanning.

Run the [Tokke–Vinje importer tests](examples/tokke_vinje/README.md) when editing
the data example. Keep upstream data external and check its redistribution
terms before adding fixtures.

Update the [user guide](docs/rust.md) when supported inputs or results change
and the [paper](paper/paper.typ) when the mathematical model changes.
