# Dispatch experiments, 11 December 2026

The main improvement is earlier access to a feasible water plan. The
weekly Tokke–Vinje searches still used essentially the entire allowance.
In the 60 second run the first verified plan appeared 12.9 seconds earlier
and the final objective rose by 0.83%. The day case returned sooner with
a higher objective. The small fixed-delay day case got slower.

## Method

We compared the release `schedule` example on main at `1cf5feb` with the
upgrade using the [comparison inputs](testing.md#comparing-solvers).
All starts were cold. Tokke–Vinje uses the pinned public operating profile
from 2024-09-01 00:00 UTC. The synthetic cases use the bundled cascade.
The historical synthetic benchmark archive from issue 101 was unavailable.
The synthetic results below cannot be compared numerically with that review.

The Linux host reported AMD EPYC 9V74 with a two CPU quota. We used Rust
1.98.1, SCIP 10.0.2 from the scip-sys binary distribution and PIQP 0.8.1
at the repository's pinned revision, compiled with Eigen 3.4.1. Some runs
shared CPU with compilation or another single-threaded run. These are
individual measurements, sensitive to load, scheduling and time limits.
They establish neither a general speedup nor an optimality bound.

Temporary timing probes recorded elapsed time from the start of
`solve_schedule` to the first incumbent accepted after finer replay.
For the history continuation this is when the initial incumbent becomes
available before commitment search. Inside dispatch it is when a converged
replay first updates the best schedule. Return time covers the process,
including preparation and JSON output. The deadline is checked between
numerical operations, so final return can exceed the nominal allowance.
The comparison script measures return time without requiring these probes.

## Results

Each cell shows first verification in seconds, return in seconds and verified
objective rounded to whole units. Failed runs show return time alone. We used
30 seconds except in the last row. Baseline runs without a solution never
produced an accepted incumbent. The final adjustment to the river initializer
applies only to dispersed cases, which we measured again after that change.

| Case | Main | Upgrade |
| --- | ---: | ---: |
| Fixed 24 h | 0.095 / 0.189 / 100,493 | 0.378 / 0.483 / 100,493 |
| Fixed 168 h | failed in 7.68 | 2.06 / 12.70 / 435,532 |
| Fixed 336 h | failed in 7.65 | 2.00 / 12.74 / 751,910 |
| Distributed 24 h | failed in 30.03 | 0.002 / 0.273 / 40,286 |
| Distributed 168 h | failed in 30.16 | 0.013 / 30.03 / 280,595 |
| Distributed 336 h | failed in 30.22 | 0.487 / 30.11 / 569,547 |
| Tokke–Vinje 24 h | 4.59 / 28.82 / 691,661 | 4.87 / 11.56 / 744,696 |
| Tokke–Vinje 168 h | 14.63 / 30.21 / 5,726,763 | 14.20 / 30.41 / 5,730,465 |
| Tokke–Vinje 168 h, 60 s | 30.26 / 60.18 / 5,692,216 | 17.34 / 60.72 / 5,739,481 |

In a separate uninstrumented 30 second run the 24 hour Tokke–Vinje result
was 716,922 in 30.09 seconds on main and 744,698 in 13.40 seconds on the
upgrade. The fixed 24 hour example took 0.197 and 0.206 seconds respectively.
Longer allowances can change the proposal and the sequence of commitments.
They need not increase revenue on independent cold starts.

## What changed and what failed

1. The approximate commitment model accepts a 1% relative gap. A partial
   continuation of running units gives SCIP a candidate to complete. A soft
   deadline for every proposal cut the weekly Tokke–Vinje objective to
   4,872,474 at 30 seconds. We rejected that policy. The soft deadline
   now applies only to the search seeded with incoming unit states.
   The separate objective bound retains its original settings.
2. The tangent solve and a local Newton correction share sparse elimination
   factors, following the [lifted Newton approach](https://doi.org/10.1137/080724885).
   The correction fixes retained interfaces and reevaluates the nonlinear
   model. It replaces a second elastic QP on rejected trials. We also
   append slack columns directly to the compressed matrices. These changes
   do not implement full nonlinear elimination, guarantee a fixed PIQP
   sparsity pattern or remove the symbolic model builder.
3. On the distributed cascade, solver changes alone left no accepted
   schedule. Continuing the measured outfalls and balancing the forebay
   supplied a verified plan for one and seven days. At 14 days a constant
   5 m³/s discharge against 6 m³/s inflow would add 1,209,600 m³ to an
   upstream reservoir with only 1,000,000 m³ of space. Moving discharge
   linearly toward mean inflow halves that increase. A regression test checks
   the terminal volume and independent finer replay. This initialization
   can still fail on other networks. It does not address the cost of global
   transport subdivision or establish that the seed is economically competitive.

On the distributed fortnight, the accepted schedule used two transport
substeps, had zero measured operating-limit violation and a normalized
time error of 0.670 (acceptance threshold 1). The weekly and fortnight
runs kept the first verified plan through return. The dispersion results
measure recovery of feasibility. A rejected trial's
nominal objective is excluded even when higher than a verified plan's.
Future comparisons should separate model preparation, commitment, numerical
factorization and replay, and report distributions across repeated runs.

## Hydraulic projection, 12 December 2026

We compared the verified-dispatch branch at `3e54563` with `4cbb3f2` using
the inputs, build settings and 30 second allowance above. The first column
repeats the earlier measurements. We added a timing probe after drawdown.
Each cell reports seconds to first verification, seconds to return and
the final objective. All seven new results passed a second check after
reading the output JSON in a separate process and calling
`SchedulingProblem::validate_replay` with default accuracy. This uses
the library's independent integration path and shares its physical laws.

| Case | Verified dispatch | Hydraulic projection | Replay normalized error |
| --- | ---: | ---: | ---: |
| Fixed 168 h | 2.06 / 12.70 / 435,532 | 1.95 / 12.16 / 435,533 | 0.011 |
| Fixed 336 h | 2.00 / 12.74 / 751,910 | 2.03 / 16.20 / 751,910 | 0.008 |
| Distributed 24 h | 0.002 / 0.273 / 40,286 | 0.002 / 5.83 / 44,975 | 0.578 |
| Distributed 168 h | 0.013 / 30.03 / 280,595 | 0.016 / 30.13 / 356,142 | 0.283 |
| Distributed 336 h | 0.487 / 30.11 / 569,547 | 0.162 / 30.10 / 616,404 | 0.277 |
| Tokke–Vinje 24 h | 4.87 / 11.56 / 744,696 | 5.29 / 12.83 / 744,414 | 0.008 |
| Tokke–Vinje 168 h | 14.20 / 30.41 / 5,730,465 | 13.27 / 30.44 / 5,730,601 | 0.703 |

The distributed plans gained 11.6%, 26.9% and 8.2% respectively. The
initial plan was unchanged. The projected plan was available at 0.81,
3.69 and 1.08 seconds respectively. The day case subsequently gained
less than 0.01 objective units. Both long searches used the rest of
their allowance without a further improvement. Access to an incumbent
inside the solver is distinct from return to the caller.

### What the experiments support

* On the distributed fortnight a coarse solution worth roughly 740,000
  failed finer replay. Reducing the number of storage variables alone
  did little for the verified objective. At the first two-subdivision
  dispatch in a development build, substitution removed 336 of 11,087
  variables. The reduced QP grew from 1,736 to 2,064 variables because
  the sparsity changed. The main benefit of this substitution is a
  shared storage formula and removal of a special elimination pass.
* The drawdown trial increases upstream generation smoothly, then uses
  the routed volume change to balance downstream discharge over each
  operating interval. A full step on the day case looked feasible on
  its starting grid and failed finer replay. Limiting the discharge
  increment using the forebay volume and backtracking on failed replay
  recovered a smaller, verified improvement. Changes in other flows,
  nonpositive prices and active limits can defeat this direction.
* The SQP correction reuses the tangent factors while the maximum
  violation contracts by at least half. This is a simplified Newton
  iteration with retained interfaces held fixed. It can stop short of
  solving all hydraulic equations. The final check still integrates
  the operating controls independently.
* We inspected `direct-dispatch-nlp` at `9037b26`. We independently
  implemented sparse workspace reuse when entries disappear, reduced
  redundant plant constraints and tried fast SCIP presolving. Fast
  presolving verified a weekly Tokke–Vinje plan in 10.48 seconds but
  finished at 5,706,311 in 30.08 seconds. We kept the default setting.
  The full direct evaluator and locally varying transport quadrature
  remain open research questions.

### Timing sensitivity

An intermediate build with repeated corrections failed to verify weekly
Tokke–Vinje within 30 seconds while parallel compilation was running.
We repeated that case sequentially without compilation on the same host.

| Weekly Tokke–Vinje | First verified (s) | Return (s) | Objective |
| --- | ---: | ---: | ---: |
| Prior upgrade | 13.43 | 30.37 | 5,730,465 |
| Projection and SQP changes before plant simplification | 13.93 | 30.50 | 5,730,465 |
| Complete build | 13.90 | 30.35 | 5,730,601 |

The repeat shows no clear weekly speed gain. It does not identify
the cause of the earlier failure. First verification remains sensitive
to the time available to each discrete and continuous solve.

### Shorter allowances

With 10 seconds allowed, the original quarter-budget cutoff stopped
the weekly drawdown at 2.5 seconds and left the objective at 280,595.
In `c65b86d` the projection shares the existing half-budget for initial
verification. The 30 second runs above had already completed projection
within the earlier cutoff. We reran the distributed cases at 10 seconds
and separately replayed each exported result. All passed.

| Distributed horizon | First verified (s) | First projected improvement (s) | Return (s) | Objective |
| --- | ---: | ---: | ---: | ---: |
| 24 h | 0.002 | 0.83 | 3.21 | 44,975 |
| 168 h | 0.013 | 4.14 | 10.06 | 356,142 |
| 336 h | 0.132 | 0.94 | 8.72 | 616,406 |

The next transport experiment should measure the cost of constructing
and replaying the 16 subdivisions on the week and eight on the fortnight.
Vary resolution by reach and interval, then compare with a globally
refined replay of the same controls. For Tokke–Vinje, measure the time
to the first feasible commitment separately from continuous restoration
before changing the numerical evaluator.
