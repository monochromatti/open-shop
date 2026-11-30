# OpenSHOP implementation backlog

Rust is the maintained implementation. The items here carry forward work needed
for full replacement coverage and record where the current solver needs better
evidence. The [previous implementation and tests](https://github.com/monochromatti/open-shop/tree/71c8344d940647cc8e2fbebed0c3883709cfed8c)
provide reference equations and regression cases.

## Scheduling and verification

- [ ] Recover short-budget cold-start reliability. Record time to the first
  schedule that passes finer replay, then compare the objective at equal wall
  times. Time commitment, feasibility restoration, revenue refinement and
  finer replay separately. Run the same discrete assignments through dispatch
  to distinguish the cost of choosing units from the cost of finding their
  flows. Test shorter early solves followed by refinement of the best verified
  schedule if early solves consume the budget. Include the pressure-loop
  regression, delayed river junctions with small reservoirs, fixed-speed pumps,
  and six-hour and full-day Tokke–Vinje.
- [ ] Rebuild the long-running optimization fuzz and rolling-horizon campaigns
  around native Rust cases. Generate physically feasible controls before
  imposing restrictions, save failing case JSON with its seed and solver
  allowance, and isolate each solve in its own process. Compare cold and warm
  replanning after changes in forecasts, outages and operating limits. Keep
  these campaigns separate from per-PR CI. The
  [earlier campaign documentation](https://github.com/monochromatti/open-shop/blob/71c8344d940647cc8e2fbebed0c3883709cfed8c/docs/qualification.md)
  describes the test scenarios.
- [ ] Make the boundary between commitment search and fixed-commitment dispatch
  explicit if changing the search policy. Keep time-budget decisions in solver
  orchestration and shared physical constraints in their existing numerical
  modules.
- [ ] Run release comparisons on full synthetic networks and Tokke–Vinje using
  equal allowances and input semantics. Preserve feasible schedules as
  reproducible controls and report objective, replay results, and variability
  across runs.

## Model and API parity

- [ ] Port spinning reserve capacity. Include eligibility and availability,
  upward and downward allocations, bounded priced shortfalls, and station
  operating points with shared tailwater at scheduled hydraulic heads. Enforce
  response-rate and duration restrictions and verify reserve values from
  returned controls. See the paper and the
  [earlier reserve tests](https://github.com/monochromatti/open-shop/blob/71c8344d940647cc8e2fbebed0c3883709cfed8c/test/reserve_tests.jl)
  for the equations and test cases.
- [x] Report a numerical objective bound and same-grid gap for the interval
  model under free or fixed unit commitment. The water-balance relaxation uses
  physical power bounds and distinguishes its scope from finer replay.
- [ ] Strengthen the global bound with measured-curve and pressure
  formulations, and restore global improvement of the feasible solution.
  Compare bounds and feasible values on the same model and objective. Use the
  paper, Lean identities and prior global tests as references.
- [x] Restore effective penalty inspection for priced targets and river
  release requirements. Add reserve penalties when reserve scheduling lands.
- [x] Restore water-value conversion and objective accounting in native units.
- [ ] Review the remaining public physical queries against the previous
  implementation. Rust exposes pointwise arrival and release-history queries,
  transport primitives and direct control reconstruction. Port missing
  behavior tests where Rust does not already cover the physical contract.
