# Working on OpenSHOP

Build a competitive open-source Rust hydropower scheduling library. The Rust API
is a primary interface, and `python/` holds a typed Python API over it, with its
guide in [docs/python-api.md](docs/python-api.md) and design in
[docs/python-design.md](docs/python-design.md). Read
[CONTRIBUTING.md](CONTRIBUTING.md) for the module structure and local checks.

## Code and language

- Use plain language. Explain unfamiliar hydraulic or numerical terms on first
  use; name the physical quantity or mathematical operation. Prefer `river
  junction`, `interval release`, `constraint_residuals`, `trial_solution`,
  and `validate_replay` to obscure workflow or auditing vocabulary. Reserve
  "certificate" for an actual mathematical proof or bound.
- Keep equations and their derivatives together in substantive modules.
  Extract functions for mathematical operations or reusable numerical methods,
  not chains of minor preparation steps. Avoid decision trees driven by
  diagnostic labels, managers or ranking systems around the equations.
- Separate model preparation, numerical evaluation, solver coordination and
  file I/O. Core routines receive the immutable prepared model; the planning
  session owns saved controls. Prepare topology and sparse derivatives once;
  reuse contiguous numerical buffers in repeated evaluations. Keep unsafe code
  at documented native-library boundaries.
- Document units, array axes and control versus hydraulic time partitions.
  Derive transport intervals from hydraulic steps and arrival events.
  Validation must not silently relax physical restrictions.
- Keep names consistent across code, API, serialization, examples and paper.
  No compatibility aliases or migration guides are needed; change the API
  directly when warranted. A structural or terminology refactor must preserve
  equations, scales, tolerances, solver settings and numerical behavior.

## Verification

- Test conservation, physical laws, operating limits, returned solutions,
  numerical convergence and input/output behavior, not private implementation
  details. Run formatting, Clippy, nextest and both Rust and JSON examples using
  `nix develop`.
- When formal statements change, build the Lean project with `lake build --wfail`
  and run `lake env lean CheckAxioms.lean`. State proof assumptions and limits.
- Update the user guide for API changes and the paper for mathematical changes.
- Benchmark realistic mixed pressure-tunnel and delayed-river watercourses.
  Use seven-day horizons first, fourteen days for scaling, and shorter cases
  to isolate numerical costs. Report time to first verified schedule, actual
  return time, and objective. Keep long experiments and logs outside the repo.
