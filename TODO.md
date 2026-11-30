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
- [ ] Implement global objective bounds for the declared interval model. Check
  outer bounds on measured curves, hydraulic domains and integer rules, and
  compare the enclosing bound with a feasible value on the **same** model and
  objective. Report absolute and relative gaps separately from finer replay.
  Include conditional bounds for fixed commitments and regressions for weak
  relaxations. Use the paper, the Lean identities and the prior global tests
  as references.
- [ ] Restore the effective-penalty inspection API. Show bounds, allowed
  violations, units, time accrual, coefficients and their origin before
  solving. Compare its reported defaults and overrides with objective terms
  and reconstructed slack costs. Rust already supports explicit priced
  targets and shortfalls.
- [ ] Restore the water-value and objective-accounting utilities. Convert
  energy-equivalent values to currency per cubic metre from explicit inputs,
  and report a breakdown of revenue, operating costs, penalties,
  reservoir inventory and river inventory. The solver already accepts explicit
  volumetric values. Keep calibration policy outside the hydraulic equations.
- [ ] Review the remaining public physical queries against the previous
  implementation. Cover pointwise arrival and history queries, transport
  checks and direct control reconstruction through the Rust API. Port missing
  behavior tests where Rust does not already cover the physical contract.
