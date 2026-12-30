# Working on Straum

Build a competitive open-source Rust hydropower scheduling library. The Rust API
is a primary interface, and `python/` holds a typed Python API over it, with its
guide and design in [docs/python-api.md](docs/python-api.md). Read
[CONTRIBUTING.md](CONTRIBUTING.md) for the module structure and local checks.

## Code and language

- Use plain language. Explain unfamiliar hydraulic or numerical terms on first
  use; name the physical quantity or mathematical operation. Prefer `river
  junction`, `interval release` and `validate_replay` to obscure workflow or
  auditing vocabulary. Reserve "certificate" for an actual mathematical proof or
  bound.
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

## Reading and reasoning

Context is limited, and what fills it early is missing when it matters. Decide
what you need to know before you read, and read only that.

- Start from the question. Write down what would settle it, then look for that.
  Stop reading when you can answer, and reason from what you have.
- Go from outline to detail. Module headers in `src` state the equations and the
  method, and `CONTRIBUTING.md` lists the modules. Read a header first, and a
  function body only for a question that the header leaves open.
- Search before opening. `docs/solver-experiments.md`, `paper/paper.typ` and the
  larger source files are too long to read whole: list their headings or search
  for a term, then read that section. Limit the output of commands, logs, issues
  and branch lists in the same way.
- Read in small steps. Several large reads at once cannot be stopped when the
  first already answers the question. Do not print again what you have seen.
- Use a subagent for a search across many files or papers when only the
  conclusion matters. Ask for the conclusion with file and line references.
- In long work, keep short notes outside the repository: findings, their sources
  and open questions. Continue from the notes instead of reading again.
- Derive before you experiment. State the mechanism, what it predicts and which
  result would refute it, and compare with the ideas that already failed. Then
  run the smallest experiment that decides. Say what is derived, what is
  measured and what is a guess.

## Verification

- Test conservation, physical laws, operating limits, returned solutions,
  numerical convergence and input/output behavior, not private implementation
  details.
- When formal statements change, build the Lean project with `lake build --wfail`
  and run `lake env lean CheckAxioms.lean`. State proof assumptions and limits.
- Update the user guide (`docs/guide.md`, `docs/watercourse.md`) for API changes
  and the paper for mathematical changes.
- Benchmark realistic mixed pressure-tunnel and delayed-river watercourses.
  Use seven-day horizons first, fourteen days for scaling, and shorter cases
  to isolate numerical costs. Report time to first verified schedule, actual
  return time, and objective. Keep long experiments and logs outside the repo.

`nix flake check` runs what CI runs, so a pass before pushing saves a round trip.
It rebuilds the crate from scratch, so use cargo inside `nix develop` while
editing. The flake only sees files that git tracks.

The solver searches in parallel until a time limit, so the same code can return
a different schedule on each run, and a slower or busier machine may find none.
Tests should therefore end by reaching their target gap, with the time limit
only as a safety net. For the same reason, one benchmark run says little:
alternate versions on an otherwise idle machine, and trust a difference only
when it exceeds the spread between repeated runs. Synthetic cases have misled us
about settings that then failed on Tokke–Vinje, so check both.

Each session starts from `main` and knows nothing of earlier ones. A result left
on a branch is likely to be worked out again. Record what you learned in
`docs/solver-experiments.md`, including ideas that failed and why, and get it
merged even when the code is dropped. Look there and at unmerged branches before
starting on a solver question.
