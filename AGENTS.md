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

Everything you read stays in your context and competes for attention with the
problem itself. A session that began by printing the bound and search modules,
the paper and the experiment log was nearly full before it had reasoned about
its question, and most of what it had read did not bear on the answer. What is
summarized away later is often the detail that mattered.

The repository is written so that little reading goes far. Module headers state
the variables, equations and method, so they usually explain a module better
than its code does. The paper and `docs/solver-experiments.md` are reference
works: each question concerns a section or two of them. Reading in small steps
pays because each answer changes what is worth reading next, while a large batch
is chosen before anything is known. A subagent that searches many files costs
this context only its conclusion, and notes kept outside the repository survive
when the context does not.

Thinking is cheap here and experiments are not. Runs are noisy and take minutes,
and many plausible ideas in the experiment log failed for a reason that could
have been derived first. A price, for example, holds for small changes of flow
only, so it cannot value a whole on/off switch. A mechanism with a prediction
makes even a failed run informative, whereas a result without one is hard to
tell from noise. Readers build on these conclusions, so they need to know which
parts were derived, measured or guessed.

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
