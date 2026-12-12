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

## Local reservoir refinement and direct pressure evaluation, 12 December 2026

We started from `a1cdd85`. At a receiving reservoir, an operating interval
with $h$ local hydraulic cells and $n$ transport subdivisions previously
required $hn$ segments before fixed-delay events. The union of both
partitions needs at most $h+n-1$. For each retained knot the solver
integrates the represented arrivals using the original delay curves.
At a river junction the downstream release still needs a separate
approximation. We kept its existing quadrature. The convergence check
continues to locate interior extrema analytically.

The flux for each delay curve is available before observation, so we
apply its coefficient directly and avoid allocating a second response
blend for every release and observation pair. In a transport-only
experiment the improved distributed week became available at 0.80 s,
the fortnight at 0.58 s. Both schedules passed the previous build's
denser replay. The weekly plan still used 16 subdivisions and the
fortnight used eight.

For the second experiment we evaluated the signed tunnel pressure loss,
machine loss and tailwater floor with explicit derivatives. Applying
this change to cell means alone gave a weekly Tokke–Vinje objective
of 5,731,894 but the day case took 29.83 s. In the first weekly
dispatch 7,457 of the 30,688 rows still sent through the general
expression evaluator were nonlinear. Using the same pressure equations
at the operating observations moved those 7,457 rows to the direct
evaluator. This left 23,231 affine rows and 28,472 local physical
equations. Other watercourses can still require general nonlinear
expressions.

The following results use `6e993fb`. We used 10 s for distributed
transport and 30 s for fixed delays and Tokke–Vinje. Times include the
same external probes used above. Some runs shared CPU with a single
build job. All seven exported plans passed the previous build's separate
finer replay with default accuracy.

| Case | First verified (s) | First projected improvement (s) | Return (s) | Objective | Prior-grid replay error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Distributed 24 h | 0.002 | 0.13 | 2.37 | 44,975 | 0.578 |
| Distributed 168 h | 0.020 | 0.78 | 10.03 | 356,144 | 0.283 |
| Distributed 336 h | 0.110 | 0.54 | 8.48 | 616,406 | 0.277 |
| Fixed 168 h | 1.95 | — | 11.98 | 435,533 | 0.011 |
| Fixed 336 h | 2.06 | — | 13.89 | 751,909 | 0.008 |
| Tokke–Vinje 24 h | 3.22 | — | 9.43 | 743,030 | 0.696 |
| Tokke–Vinje 168 h | 13.60 | — | 30.38 | 5,729,571 | 0.689 |

The weekly projected improvement arrived about five times sooner than
in the previous 10 s experiment. The optimizer continued searching
until the deadline. Differences of a few objective units across meshes
are within the integration error. On the prior grid the projected
weekly controls replayed at 356,141.94. Tokke–Vinje returned sooner on
the day case at a cost of 0.19% in objective. The weekly objective
fell 0.018% with essentially unchanged return time.

### Separate linear-row evaluator

We also tested storing the affine block in compressed row format and
bypassing the general constraint evaluator entirely when there were no
nonlinear residual expressions. The first Tokke–Vinje week reached a
verified plan in 13.05 s and returned in 30.37 s with the same objective.
On the day case, two additional runs in reverse order gave 8.77 and
8.87 s with the shared pressure evaluator alone and 8.92 and 8.84 s with
the separate linear block. The objectives matched. We discarded the
extra path because the timing differences were small and inconsistent.

The next experiment should separate time in the commitment search,
QP factorization and replay for **each proposed assignment**, then
measure the marginal verified objective gain from changing assignments.
The weekly results give little reason to expect another change to
constraint evaluation alone to shorten the overall solve.

## Cold commitment on two time grids, 12 December 2026

On Tokke–Vinje, a single full weekly commitment took 7.24 s. Its first
revenue solve spent 5.03 s on 11 iterations without finding a feasible
plan. Minimizing the change in flows restored feasibility in 0.98 s.
Starting with that restoration on the same assignment returned the
same 5,705,278 in 9.87 s instead of 14.91 s, including commitment.
On the day case this change hurt revenue, so the ordinary full search
retains the existing order.

We tried regular switching grids and price segmentation on the weekly
input. Each trial still dispatched and checked the full operating grid.
At a 2.2 s dispatch allowance, mean widths of three, four and five
intervals in the price fit yielded 5.694, 5.718 and 5.766 million.
Six and eight failed to verify in that time. A regular grid of width
four reached 5.758 million and improved to 5.802 million with a 4 s
dispatch allowance. The chosen widths are empirical and the weekly
input was used in development. The minimum of 120 intervals allows
24 price blocks. Short cases keep the full model.

Each reduced proposal and each dispatch may use up to a quarter of
the original allowance, subject to the shared deadline. For lifted
flows that need restoration, the first revenue solve also gets at most
the elapsed cost of recovery and replay. This preserves time to test
the other switching grid. With a 1% stopping threshold on the two
verified objectives the original week reached 5,839,495 in 10.43 s
but returned only after 23.97 s. At 60 s it reached 5,845,087 in
9.44 s and a later full proposal produced only 5,766,250. We used
2% to avoid that extra search. There is a tradeoff. On a wetter
variant the 1% rule continued from 6,259,183 to 6,265,122 by 30 s.
The wider threshold can forgo that improvement.

### Comparison against the previous branch

We repeated the cold release measurements above against `1733a0d`.
Each entry gives seconds to first verification, seconds to return and
objective. Some runs shared the two CPUs with builds or another solve.
Time limits affect the numerical path, especially under contention.

| Tokke–Vinje 168 h allowance | Previous | Two switching grids |
| --- | ---: | ---: |
| 10 s | failed in 3.28 | 1.17 / 6.14 / 5,765,918 |
| 15 s | 8.01 / 15.29 / 4,872,503 | 1.13 / 6.86 / 5,802,256 |
| 30 s | 13.60 / 30.38 / 5,729,571 | 1.20 / 10.14 / 5,845,087 |
| 60 s | — | 1.16 / 14.64 / 5,845,087 |

At 30 s, the new result improved the objective by 2.02% and returned
about three times as fast. At 60 s the same objective was available
after 8.87 s. Additional time spent trying to improve it did not pay
off in this run.

In three additional paired 10 s runs the previous binary found no
verified schedule. The new binary first verified in 1.69, 1.85 and
1.72 s and returned in 6.58, 6.83 and 7.15 s. Each returned 5,765,918.
A separate finer replay of the 30 s solution gave 5,845,070 with
normalized error 0.485 (acceptance limit 1).

### Sensitivity and scaling

These are synthetic variations of the same week, using one change
at a time. Rotate the hourly price vector three entries to the left,
or multiply every reservoir inflow series by 0.9 or 1.1. We chose
the widths before running these variants and examined them while
choosing the stopping rule. They are not independent historical weeks.

| Case | Previous | Two switching grids |
| --- | ---: | ---: |
| Shifted prices, 10 s | failed in 10.45 | 3.23 / 6.94 / 5,738,325 |
| Less inflow, 10 s | failed in 10.09 | 2.52 / 7.83 / 5,226,600 |
| More inflow, 10 s | failed in 10.38 | 2.34 / 10.09 / 6,259,183 |
| Shifted prices, 30 s | 13.98 / 30.50 / 5,717,816 | 2.45 / 7.88 / 5,738,325 |
| Less inflow, 30 s | 16.10 / 30.09 / 4,285,319 | 1.71 / 8.38 / 5,226,600 |
| More inflow, 30 s | 28.53 / 30.29 / 6,249,881 | 2.04 / 13.64 / 6,259,183 |
| Fixed cascade 168 h, 30 s | 1.95 / 11.98 / 435,533 | 0.14 / 6.43 / 435,532 |
| Fixed cascade 336 h, 30 s | 2.06 / 13.89 / 751,909 | 0.42 / 8.66 / 751,910 |
| Tokke–Vinje 24 h, 30 s | 3.22 / 9.43 / 743,030 | 2.64 / 8.84 / 743,030 |

All returned schedules in the new columns passed a separate finer replay.
The weekly fixed cascade lost 0.51 objective units, less than the change
on finer replay. The day case uses the original algorithm and indicates
timing variation. The change does not address distributed travel times,
warm starts, prescribed commitment, reserve groups or discrete river
states. Testing additional historical weeks would help quantify the
risk of early stopping when both grids miss the same opportunity.

## When both partitions miss the same switch, 12 December 2026

The 2% stopping rule in `32b3da4` failed even with **zero** disagreement.
We removed it. Both reduced models now supply feasible starting schedules
during the first half of the time allowance. The next commitment search
uses every original operating interval, including switches inside both
sets of blocks. The deadline is cooperative. The full proposal can time
out or yield a poor linearization, so this change alone cannot establish
an optimality gap.

We constructed two 120 h cases with 100 m constant head, 90% efficiency
and 5 m³/s minimum turbine flow. At 100 currency/MWh, both have simple
upper bounds from the total available water.

* **Limited water.** Only the first two hours have a positive price.
  There are 19,000 m³ available, enough for one hour at minimum flow
  but less than the 36,000 m³ required for both. Both grids earned
  zero. The full model earned 465.975 by using all water in one hour.
* **Flat price and a spill outlet.** A single 6 m³/s inflow in the
  second hour delivers 21,600 m³ to an initially empty 10,000 m³
  reservoir. Storage cannot support a later hour at minimum discharge.
  Both grids bypassed the turbine and earned zero. The full model
  generated during the pulse, spilled nothing and earned 529.74.

Both improved schedules matched the analytic optima. Separate case-wide
numerical upper bounds were 465.975005 and 529.740008. The corresponding
Rust tests cover the strict gap check and the ordinary solve.

### Full switching search

The same release timing probes and replay checker gave these results.
First verification can refer to a poor initial solution, as in the two
counterexamples. Timings include some overlap with builds and tests.

| Case | Allowance (s) | First verified (s) | Return (s) | Objective |
| --- | ---: | ---: | ---: | ---: |
| Limited water | 5 | 0.017 | 0.299 | 465.975 |
| Flat price and spill outlet | 5 | 0.020 | 0.119 | 529.74 |
| Tokke–Vinje 168 h | 10 | 1.49 | 10.14 | 5,765,918 |
| Tokke–Vinje 168 h | 15 | 1.49 | 15.30 | 5,802,256 |
| Tokke–Vinje 168 h | 30 | 1.19 | 22.83 | 5,845,087 |
| Shifted prices | 10 | 3.51 | 9.68 | 5,738,325 |
| Less inflow | 10 | 1.77 | 10.18 | 5,226,600 |
| More inflow | 10 | 1.53 | 9.27 | 6,259,183 |
| Fixed cascade 168 h | 30 | 0.19 | 19.33 | 435,532 |
| Fixed cascade 336 h | 30 | 0.34 | 16.54 | 751,911 |

All schedules passed separate finer replay. On the original week the best
objective appeared at 8.26 s. Checking a full-grid proposal increased
return time from 10.14 to 22.83 s without improving that objective.
Both fixed cascades also took longer. These are individual measurements.

### Limits of the case-wide bound

We separately ran `objective_bound` with case scope on the earlier
5,845,087 weekly schedule. The common-grid value was 5,845,087 and
the numerical upper bound was 24,719,080, a 323% relative gap. The
5 s solver allowance cost 43.96 s wall time including construction,
with resident memory observed above 5 GB. This bound cannot establish
near-optimality for this week. Its looseness does not measure actual
lost revenue.

The optional `solve_with_gap` uses a separate case-wide bound and
improvement pass and rejects results outside the requested relative
gap. The guarantee is numerical and limited to the common discrete
model. Improving the weekly relaxation and reducing its construction
cost remain open problems.

## Case-wide bounds without heuristic commitment starts

We compared alternative relaxations on the same 168 h Tokke–Vinje
schedule valued at 5,845,087 on the common hydraulic grid. These tests
measure *bounding* a supplied schedule. Generating that schedule took
22.83 s in the earlier 30 s search. A tighter upper bound does not
increase its revenue.

The original 5 s experiment in the preceding section gave a 323% gap.
Timing probes on a repeat showed that building the first linear model
took about 0.83 s. Its presolved model had 93,007 constraints. SCIP
spent 1.68 s presolving and did not finish the root linear program
within the first half of the allowance. The dual bound was still
24,719,080. Entering spatial search with less than one second remaining
then triggered most of the memory use and elapsed time.

We tested the following variants with the same initial conditions.
Probes used the optimized development profile, SCIP 10.0.2, one solver
thread and the same two-CPU environment, sometimes shared with builds.
The allowance column refers to the first SCIP call except in the
original two-pass run. Results depend on whether the root solve finishes.

| Formulation | Allowance (s) | Upper bound | Relative gap |
| --- | ---: | ---: | ---: |
| Shared pressure variables and head propagation | 20 | 24,702,389 | 322.62% |
| Same with continuous unit indicators | 10 | 24,702,389 | 322.62% |
| Water balances and conversion bounds alone | 5 | 6,773,763 | 15.89% |
| Also propagate head ranges | 5 | 6,773,408 | 15.88% |
| Add one projected power plane per turbine cell | 5 | 6,701,105 | 14.65% |
| All active projected planes | 5 | 20,554,265 | 251.65% |
| All active projected planes | 14 | 6,517,092 | 11.50% |

The last three variants project valid planes onto discharge by maximizing
the head term over its reachable interval. The single plane was tightest
at maximum discharge. Two more 5 s runs gave the same bound but first
finished the root relaxation near the time limit. We kept the simpler
conversion bounds. They left 20,457 constraints after presolve and
required about 374 MB resident memory at the end of the first solve.
The benefit came primarily from finishing the root solve. Propagating
reachable head ranges contributed little on this week but also tightens
the second stage without removing physically possible heads.

The initial MILP can use the full SCIP allowance. If it finishes with
time remaining and the gap is still open, spatial search can tighten
the bound. This remains expensive. In a 30 s probe the compact MILP
solved to 6,772,951 in about 10 s. The subsequent spatial model exceeded
5 GB resident memory and did not improve the bound. Increasing the
allowance can still cause large overruns during model translation.

### Strict acceptance

We supplied the previously replayed schedules through `set_schedule`
and timed `solve_with_gap` after that import. The solver reconstructs
and replays the plan on the common partition. No price segmentation,
local commitment search or SCIP primal heuristics run in this path.
The 20% acceptance threshold below is a test input, not a recommended
quality target. We used a 5 s SCIP allowance in every row.

| Case | Check wall time (s) | Reconstructed value | Upper bound | Numerical gap |
| --- | ---: | ---: | ---: | ---: |
| Tokke–Vinje 168 h | 5.82 | 5,845,087 | 6,773,408 | 15.88% |
| More inflow | 5.69 | 6,259,183 | 7,276,582 | 16.25% |
| Less inflow | 5.59 | 5,226,600 | 6,264,065 | 19.85% |
| Shifted prices | 5.47 | 5,738,325 | 6,777,711 | 18.11% |
| Tokke–Vinje 24 h | 34.53 | 743,029 | 893,772 | 20.29% |
| Fixed cascade 168 h | 5.10 | 435,532 | 621,102 | 42.61% |
| Fixed cascade 336 h | 5.20 | 751,911 | 1,109,287 | 47.53% |

The last three checks correctly rejected the requested gap. On the day
case a repeat had taken 5.58 s with a 20.33% gap. Whether the first
pass finishes in time to enter the large spatial model matters.

On a cold start, the strict solver found and verified the limited-water
and spill-pulse solutions at 465.975 and 529.740 in 0.60 and 0.09 s,
respectively. Both achieved the requested relative gap of 0.00001.
The cold weekly case returned no verified incumbent in 5.42 s. When
supplied the original weekly schedule, a request for 1% failed in
5.44 s with the same 15.88% gap. The gap is an upper limit on possible
improvement in the numerical interval model, not a measurement of lost
revenue or a machine-checked proof.

### Shared intake losses on the full grid

For a quick repeat with a saved schedule, build once and run the example
directly. The last argument defaults to 0.05. This example leaves the
library tolerances unchanged. It exits unsuccessfully if the requested
gap cannot be verified. Its timer includes problem preparation and import.

```sh
cargo build --example check_gap
target/debug/examples/check_gap case.json schedule.json 30 0.05
```

We used the same 168 h Tokke–Vinje schedule as above. The earlier search
first verified a schedule at 1.19 s and returned at 22.83 s. The following
measurements start after import and include reconstruction and finer replay.
The verified objective is 5,845,087.42. At 5% the upper bound must be at
most 6,137,341.79. These experiments measure the cost of bounding a saved
plan. They do not measure time to find that plan from scratch.

An independent continuous relaxation in HiGHS gave 6,773,728. Replacing
separate maxima for interpolated efficiency columns with a same-discharge
estimate gave about 6,454,198. Charging for the common Tokke tunnel loss
brought this to about 6,235,490. These exploratory estimates served only
to locate the largest terms. The implemented inequalities use Bernstein
bounds on entire polynomial cells, including extrapolation, as derived
in the paper.

We also tested [optimization-based bound tightening](https://doi.org/10.1007/s10898-016-0450-4). We restricted the
relaxation to objectives at least as good as the verified plan and reused
the LP basis for 18 minimizations and maximizations. At indices 12, 84 and
150 the main tunnel retained its entire 0–128 m³/s range and Vinjevatn
retained its entire storage range. Bandak narrowed to 0.676–0.843,
0.403–0.981 and 0.660–1.000 of its storage range. The 60.2 s cost made
this a poor first step for the weekly check. No auxiliary LPs were added
to the solver.

| Weekly SCIP experiment | Wall time (s) | Upper bound | Gap |
| --- | ---: | ---: | ---: |
| Earlier relaxation | 5.82 | 6,773,408 | 15.88% |
| Conversion and four single-tunnel loss supports, fixed gross head ceiling | 5.55 | 6,195,632 | 6.00% |
| Parallel losses and variable levels, eight supports using tunnel flows | 47.65 | 6,134,371 | 4.949% |
| Same, summed unit flows and LP scaling mode 2, six supports | 22.35 | 6,136,660 | 4.988% |
| Summed unit flows and LP scaling mode 2, eight supports | 21.42 | 6,134,371 | 4.949% |

We kept eight equally spaced supports for multi-layer intakes and one
at capacity for a single layer. A separate continuous HiGHS solve of
the eight-support formulation also gave 6,134,371 to the nearest unit.
SCIP can stop at the requested dual bound using the replayed objective,
even if its internal primal bound is weak. The application checks the
returned gap again. These are single development-build runs on a shared
machine, with some compilation overlap. The numerical upper bounds apply
to the common hydraulic grid, with separate finer replay of the schedule.

The standalone example reported 19.58 s on a repeat of the original
week. The following times include executable startup and JSON parsing,
measured outside the process so rejected runs use the same clock.
Weekly Tokke–Vinje cases received 30 s of SCIP time. Shorter checks
and the fixed cascades received 5 s. Every row used the 5% target.

| Saved schedule | Wall time (s) | Verified value | Upper bound | Gap |
| --- | ---: | ---: | ---: | ---: |
| Tokke–Vinje 168 h | 19.90 | 5,845,087 | 6,134,371 | 4.949% |
| More inflow | 30.97 | 6,259,183 | 6,642,900 | 6.130% |
| Less inflow | 30.97 | 5,226,600 | 5,608,379 | 7.305% |
| Shifted prices | 31.10 | 5,738,325 | 6,133,341 | 6.884% |
| Tokke–Vinje 24 h | 5.14 | 743,029 | 775,594 | 4.383% |
| Fixed cascade 168 h | 5.16 | 435,532 | 619,701 | 42.286% |
| Fixed cascade 336 h | 5.31 | 751,911 | 1,107,630 | 47.309% |

The day and original week passed. The other five were rejected. The
weekly sensitivity runs had a larger allowance than in the earlier
table. Their changes therefore include the effect of additional time.
The fixed cascades still have very loose bounds. Short allowances can
expire before SCIP finishes the initial LP, leaving only a weak dual
bound. For example, the earlier eight-support tunnel-flow formulation
reported a 331% gap after 15.63 s.

Two small cold checks with 5 s allowances returned 465.975 in 1.23 s
and 529.740 in 0.17 s for the narrow price and spill cases respectively.
The strict solver verifies the returned candidate after the bound search.

### Cold starts from the full-grid integer relaxation

Run the strict path without loading a plan. The example defaults to a
relative gap of 0.05. The last argument changes only the requested gap.

```sh
cargo build --example check_gap
target/debug/examples/check_gap case.json cold 30 0.05
```

On revision `5999915`, a 30 s cold check returned no verified schedule
on either Tokke–Vinje grid. Actual wall times were 30.13 s for the day
and 30.44 s for the week. The compact model solved for reservoir
withdrawals but discarded its integer solution when a river gate was
selectable. For controlled releases a positive net capacity determines
the gate opening uniquely from the withdrawal.

We tested depth-first branch and bound with most-fractional branching
and separation disabled in the compact cold model. SCIP primal heuristics
remained off. On the original week, an instrumented run reached an
integral relaxation in 16.25 s after 144 nodes. Evaluating its controls
gave 5,915,136 and violated physical limits. After nonlinear dispatch,
reconstruction and finer replay, the objective was 5,905,952 at 36.29 s.
The final version uses the requested gap to terminate the integer solve
and checks the physical gap separately. No local failure removes an
assignment from the upper bound.

The formulation borrows the master/subproblem structure from
[Duran and Grossmann](https://doi.org/10.1007/BF02592064). Their convexity
assumptions do not hold here. The upper bound comes from global envelopes,
independently of convergence or stationarity of the dispatch solve.

#### Projection on the common grid

We compared two continuous subproblems for the same integer decisions.
One maximizes revenue on an adaptive grid. The other minimizes the
time integral of squared changes in discharge and river release on the
master grid. Every candidate must pass reconstruction and finer replay.
The projection is a local nonlinear solve. We do not require or claim a
globally nearest point.

* On the day, the adaptive solution used 211 hydraulic intervals. Its
  controls on the original 24 intervals violated an operating limit by
  2.17e-6 in normalized units. Rebuilding the bound on the larger grid
  reached a 3.003% gap in 22.29 s. Projecting onto the original model
  reached 3.024% in 3.80 s, including 0.07 s for the projection itself.
* On the wet week, an adaptive dispatch verified at 6,478,506 on a finer
  grid. Rebuilding the global bound ran out of time at a 242% gap after
  65.97 s. In a separate run, projection after adaptive dispatch verified
  6,387,185 with a 4.004% gap on the original grid at 57.22 s.
* Direct projection of the master's integer solution reached 5,905,951
  on the original week. On the day it verified only 712,795. This explains
  the order of operations. Check the physical gap after direct projection
  and continue to revenue optimization when it is too large.
* Early acceptance trades objective improvement for speed. On the dry
  week, direct projection returned 5,377,683 within the requested gap.
  Running revenue dispatch instead returned 5,443,375 in 60.44 s.

#### Final cold checks

Every row below starts with no saved controls. The last argument to
`check_gap` was omitted, giving a 5% target. All operating intervals
remain free unless prescribed by the input. Timings are single runs
of the optimized development build on a shared host, with some overlap
with compilation and tests. We measured wall time outside the process,
including parsing, preparation and validation. The strict call releases a
verified plan only on return. The day had an earlier verified projection
of 712,795 at 0.48 s in an instrumented trial. On the original week the
first verified projection already passed the target.

| Case | Allowance (s) | Wall time (s) | Verified value | Upper bound | Gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tokke–Vinje 24 h | 10 | 4.82 | 752,942 | 775,711 | 3.024% |
| Tokke–Vinje 168 h | 30 | 20.39 | 5,905,951 | 6,134,374 | 3.868% |
| Less inflow | 30 | 17.70 | 5,377,683 | 5,608,427 | 4.291% |
| Shifted prices | 30 | 20.28 | 5,905,247 | 6,133,341 | 3.863% |
| More inflow | 60 | 44.95 | 6,478,511 | 6,642,900 | 2.537% |
| Fixed cascade 168 h | 15 | 15.08 | 435,473 | 576,932 | 32.484% |
| Fixed cascade 336 h | 15 | 15.14 | — | 1,114,589 | — |

The two fixed cascades failed the acceptance test. The fortnight produced
no verified schedule in the allowance. The wetter week remains sensitive
to dispatch time and hydraulic refinement. A separate 30 s trial failed
to verify an incumbent. The fixed cascades and the wetter week need
further work. These checks do not guarantee either a runtime or a global
optimum. They compare a physical objective with a numerical bound on the
same finite grid.

### Local shared-loss supports in the cold master

We profiled revision `3299680` on the 168 h Tokke–Vinje case. The root
LP accounted for 24,518 of 28,465 simplex iterations. The entire integer
solve took 16.34 s and the first verified plan returned at 17.95 s.
The root iteration count motivated a change to the sparsity of the LP.

* Summing water balances to express water value through terminal inventory
  gave an equivalent objective, but the LP was still at the root after
  43,803 iterations and 30 s. Disabling presolve on the original model
  took 25.51 s to return a plan. Neither change was retained.
* Replacing every shared and individual head deviation with its reachable
  ceiling and using four shared tangents returned 5,903,718 with a 4.52%
  gap in 7.72 s. The dry case failed to verify a schedule, and the wet
  case missed the target with a 5.60% gap. This variant was rejected.
* A common auxiliary head variable kept the original dual bound but
  failed to verify a schedule within the 22 s development allowance.
* Removing the storage columns only from the repeated multi-layer
  supports kept the single-layer level information. The integer solve
  took 10.18 s (21,021 root iterations, 25,072 total). The first verified
  plan returned at 11.61 s. This is the variant used below.

The cubic tangent inequality in the paper holds over all feasible
discharges. It changes the relaxation, never the permitted switching
times or the physical model. A saved incumbent and subsequent bounding
passes still use all the storage terms. A falling-forebay test compares
both numerical bounds with a known optimum for unequal parallel pipes.

| Cold case | Allowance (s) | Earlier wall (s) | New wall (s) | Verified value | Upper bound | Gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Tokke–Vinje 24 h | 10 | 4.82 | 3.24 | 750,657 | 779,243 | 3.808% |
| Tokke–Vinje 168 h | 30 | 20.39 | 12.15 | 5,939,720 | 6,162,777 | 3.755% |
| Less inflow | 30 | 17.70 | 12.61 | 5,381,743 | 5,636,165 | 4.727% |
| Shifted prices | 30 | 20.28 | 11.22 | 5,915,446 | 6,163,660 | 4.196% |
| More inflow | 60 | 44.95 | 57.07 | 6,414,688 | 6,672,899 | 4.025% |
| Fixed cascade 168 h | 15 | 15.08 | 15.09 | 435,474 | 576,932 | 32.484% |
| Fixed cascade 336 h | 15 | 15.14 | 15.24 | — | 1,114,589 | — |

The two fixed cases again failed strict acceptance. All five Tokke–Vinje
cases passed. The wet week cost 12.12 s more and lost 0.99% in objective.
The day lost 0.30%. The original week gained 0.57%. Changes in the master
alter which assignment is reached first, so an earlier feasible plan
can have a higher or lower objective.

As in the preceding table, wall times include startup through return,
and a verified plan is available to the caller only on success. Two more
runs of the original week gave identical values and gaps in 18.93 and
12.67 s on the example's internal clock, compared with 12.09 s in the
table run. The slowest repeat shared CPUs with compilation and another
benchmark. These are development measurements with variable contention.
