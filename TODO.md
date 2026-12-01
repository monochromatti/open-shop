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
- [x] Restore isolated fuzz and rolling-horizon campaigns for native Rust
  cases. Generate restrictions from verified reference schedules and save
  each input with its seed and solver allowance. Compare cold and warm
  replanning after forecast changes, outages and tighter limits.
- [ ] Expand the campaign corpus with varied watercourse sizes, pumping and
  distributed transport. Keep long campaigns separate from per-PR CI.
- [ ] Make the boundary between commitment search and fixed-commitment dispatch
  explicit if changing the search policy. Keep time-budget decisions in solver
  orchestration and shared physical constraints in their existing numerical
  modules.
- [ ] Run release comparisons on full synthetic networks and Tokke–Vinje using
  equal allowances and input semantics. Preserve feasible schedules as
  reproducible controls and report objective, replay results, and variability
  across runs. Compare the best verified objective at several short time
  allowances. A longer allowance can spend more time on each commitment and
  leave less time to examine alternatives.

## Model and API parity

- [x] Port spinning reserve capacity. Include eligibility and availability,
  upward and downward allocations, bounded priced shortfalls, and station
  operating points with shared tailwater at scheduled hydraulic heads. Enforce
  response-rate and duration restrictions and verify reserve values from
  returned controls. See the paper and the
  [earlier reserve tests](https://github.com/monochromatti/open-shop/blob/71c8344d940647cc8e2fbebed0c3883709cfed8c/test/reserve_tests.jl)
  for the equations and test cases.
- [x] Report a numerical objective bound and same-grid gap for the interval
  model under free or fixed unit commitment. The water-balance relaxation uses
  physical power bounds and distinguishes its scope from finer replay.
- [x] Use the global relaxation to propose a better dispatch and retain the
  improvement only when the original equations and finer replay pass.
- [x] Couple pressure, measured conversion curves and reserve activation in
  SCIP's nonlinear interval model. Return the available linear bound when
  the nonlinear search has not established a tighter one.
- [ ] Reduce the time required to get a useful nonlinear bound on multi-plant
  watercourses. Compare the time to the first finite bound and the remaining
  gap on the same grids and with the same feasible schedule.
- [x] Restore effective penalty inspection for priced targets and river
  release requirements and reserve shortfalls.
- [x] Restore water-value conversion and objective accounting in native units.
- [x] Restore public physical queries and control-grid refinement. The Rust
  API exposes directed release history, pointwise arrivals, transport
  primitives and reconstruction from physical controls. Refinement retains
  existing operating data and arrival averaging windows.
