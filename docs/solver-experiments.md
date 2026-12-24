# Solver benchmarks

The full-grid bounded solve and the ordinary schedule search answer
different questions. The former returns a plan only when the verified
objective is within the requested numerical gap. The latter can return a
feasible plan without an upper bound. A rejected gap does not establish
infeasibility.

## Reproduction

Use the [comparison inputs](testing.md#comparing-solvers) and the pinned
Tokke–Vinje operating profile starting on 2024-09-01 at 00:00 UTC. The
synthetic cases use the bundled cascade. The unpublished synthetic inputs
in [issue 101](https://github.com/monochromatti/open-shop/issues/101)
were unavailable. Those timings cannot be compared directly with ours.

The Tokke–Vinje results below predate a correction of the imported turbine
efficiency, which no longer depends on head. Incomes and gaps from the
current importer are not comparable with them.

Build once and run the example directly. The last argument defaults to
0.05. An unmet gap exits unsuccessfully. When a finite bound is available, the example
prints the objective, upper bound and gap even on a miss. A missing objective
has no gap. Times are in seconds. `elapsed` includes case
preparation, schedule import and verification. `search` measures only the
bounded search, `first_verified` is relative to its start, and `bounding`
sums all relaxation calls. The first verification can precede later bound
tightening, and plans are
dispatched in parallel beside the search, so these times are not additive.

```sh
cargo build --example check_gap --example schedule
target/debug/examples/check_gap case.json cold 30 0.05
target/debug/examples/schedule case.json 30 > /tmp/plan.json
target/debug/examples/check_gap case.json /tmp/plan.json 30 0.05
```

For the wet and dry variants multiply all reservoir inflow series by 1.1
and 0.9 respectively, leaving the river input unchanged. For shifted
prices rotate the weekly price series left by three hours.

We used the optimized development profile with Rust 1.98.1, SCIP 10.0.2
and PIQP 0.8.1 on a shared two-CPU Linux worker. Wall times below include
process startup and file I/O. Some runs overlapped compilation, tests or
another case. Native solves stop cooperatively and can exceed the nominal
allowance. Treat individual times as observations. Control decisions are
held over operating intervals. Hydraulic steps may be refined independently.

## Cold starts with a 5% target

The reported upper bound covers case-permitted commitments on the common
finite hydraulic grid. Every successful plan passed reconstruction and
independent finer replay. The first verified projection passed the target
on the original week. An instrumented development run recorded it at
11.61 s. The CLI exposes a plan only at return.

| Case | Allowance (s) | Return (s) | Verified value | Upper bound | Gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tokke–Vinje 168 h | 30 | 12.65 | 5,939,720 | 6,162,777 | 3.755% |
| Tokke–Vinje 24 h | 10 | 3.00 | 750,657 | 779,243 | 3.808% |
| Fixed cascade 168 h | 15 | 15.08 | 435,474 | 576,932 | 32.484% |
| Fixed cascade 336 h | 15 | 15.14 | — | 1,114,589 | — |
| Less inflow | 30 | 28.98 | 5,381,743 | 5,636,165 | 4.727% |
| Shifted prices | 30 | 18.51 | 5,915,446 | 6,163,660 | 4.196% |
| More inflow | 60 | 57.60 | 6,414,688 | 6,672,899 | 4.025% |

Both fixed-cascade checks rejected the requested gap. The weekly plan
missed it and the fortnight had no verified incumbent. These results
do not limit the separate ordinary solve below.

## Comparison with the previous search

The previous version (commit `027d57c`) proposed on/off plans with a linear
model and dispatched them one after another. Both versions were built with the
same toolchain and profile and ran one at a time on four cores, on the same
input files.

`examples/schedule.rs`, income of the returned verified schedule. A dash means
that no verified schedule was returned.

| Case | Allowance (s) | Previous | Now | Change |
| --- | ---: | ---: | ---: | ---: |
| Tokke–Vinje, 7 days, previous import | 45 | 5,930,290 | 5,992,333 | +1.0% |
| Tokke–Vinje, 7 days | 45 | 4,448,779 | 5,775,273 | +30% |
| The same, listed gate positions | 45 | 3,832,320 | 5,776,254 | +51% |
| Tokke–Vinje, 14 days | 60 | 8,085,098 | 12,682,606 | +57% |
| The same, listed gate positions | 60 | — | 12,678,317 | |
| Two joined lakes, 7 days | 15 | 442,519 | 445,215 | +0.6% |
| One lake with a tunnel and four units, 7 days | 15 | 446,858 | 450,008 | +0.7% |
| Adjustable gates, 7 days | 15 | 536,608 | 547,110 | +2.0% |
| Cascade with fixed delay, 7 days | 15 | 435,533 | 435,486 | −0.01% |
| Cascade with spread-out delay, 7 days | 15 | 417,808 | 417,807 | 0.00% |

The first row uses the file from the previous importer. The other Tokke–Vinje
files include spillways, bypasses, transfer costs and nominal efficiency
curves. The previous search returned poor schedules for them.

The previous search stopped by itself after 2 to 11 seconds on the five synthetic
cases. The present one continues until the bound proves 0.1% or the time is up.

`examples/check_gap.rs` with a target of 0.1%, verified gap to the upper bound:

| Case | Allowance (s) | Previous | Now |
| --- | ---: | ---: | ---: |
| Tokke–Vinje, 7 days | 45 | — | 1.06% |
| Two joined lakes, 7 days | 15 | 5.77% | 1.07% |
| One lake with a tunnel and four units, 7 days | 15 | 28.1% | 0.59% |
| Three lakes joined by rivers, 7 days | 15 | 4.81% | 0.43% |
| Adjustable gates, 7 days | 15 | 5.36% | 1.34% |
| Cascade with fixed delay, 7 days | 15 | 8.44% | 5.20% |
| Cascade with spread-out delay, 7 days | 15 | 17.3% | 14.7% |

The two delayed cascades still have loose bounds.

## Numerical design decisions

The integer master and continuous dispatch follow the decomposition
idea in [Duran and Grossmann](https://doi.org/10.1007/BF02592064).
Hydraulic dispatch is nonconvex. A failed local solve cannot eliminate
an assignment from the case-wide bound. Only global envelopes enter that
bound. The [paper](../paper/paper.pdf) derives the conversion and shared
intake inequalities.

- **Physical projection.** The first integer solution on the original
  week produced 5,915,136 when reconstructed, but violated operating
  limits. Projecting onto the physical equations by minimizing integrated
  squared flow changes yielded a verified 5,905,951 in an earlier master
  formulation. Direct projection on the day yielded only 712,795. When
  the requested gap remains open, revenue dispatch can improve that
  solution. We verify every candidate on the bound's grid.
- **Full switching freedom.** Two profitable hours can compete for
  enough water to run for only one hour. A commitment model that groups
  both can miss the entire opportunity. The regression suite checks this
  case and a one-hour inflow pulse at flat prices.
- **Storage and shared losses.** In an instrumented weekly comparison
  the original master took 16.34 s and 24,518 root LP iterations.
  Using reachable head ceilings on shared loss rows and retaining
  variable levels on single-layer intakes reduced this to 10.18 s and
  21,021 iterations. The verified objective rose by 0.57% on the original
  week. The wet week took 57.07 s instead of 44.95 s and lost 0.99%
  in objective. These are individual runs. Changing the relaxation
  changes the order in which assignments reach dispatch.
- **Rejected alternatives.** Replacing all head deviations with ceilings
  and using four shared tangents passed the original week in 7.72 s but
  missed the wet and dry targets. Eighteen auxiliary optimizations for
  [bound tightening](https://doi.org/10.1007/s10898-016-0450-4) took
  60.2 s and left the main tunnel's full 0–128 m³/s range unchanged at
  indices 12, 84 and 150. Neither approach is part of the solver.

## Isolating the effect of reservoir drawdown on the bound

The fixed cascade includes a pair of tunnels drawn in opposite directions
between a reservoir and an intake. Their pressure drops cannot raise the
intake above the reservoir when the turbines draw water. In the compact
relaxation the flows conserve water, but a loose pressure domain can still
allow excessive generation. The [paper](../paper/paper.pdf) derives two
linear inequalities from the supply level and discharge capacity.

To measure the bound independently of schedule quality, keep a single
replayed schedule for each horizon. Run both versions of `check_gap` with
the same input and plan. For example, with a [fixed cascade](testing.md#comparing-solvers)
in `case.json` and an ordinary solve that passes replay, run

```sh
target/debug/examples/schedule case.json 30 > /tmp/plan.json
/tmp/baseline/check_gap case.json /tmp/plan.json 5 0.05
/tmp/candidate/check_gap case.json /tmp/plan.json 5 0.05
```

A missed target exits unsuccessfully. Record the reported gap in either
case. These runs used the optimized development profile and previously
saved schedules. Generating another schedule can change the comparison.

| Fixed delay | Replayed value | Previous upper bound | With drawdown | Previous gap | New gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| 168 h | 435,532 | 619,701 | 526,139 | 42.286% | 20.804% |
| 336 h | 751,911 | 1,107,630 | 982,709 | 47.309% | 30.695% |

Both orders gave the same rounded results in two paired runs at five
seconds per search. The verified values did not change. The upper bounds
still leave substantial uncertainty. These gaps cannot be compared
directly with cold starts on a different hydraulic grid.

An earlier experiment added the planes before recovering any controls.
On the fixed week it reached an upper bound of 525,316 but supplied no
controls in 15 seconds. We therefore retain the original cold master and
add the level constraints only when a feasible schedule is available,
including subsequent tightening after cold recovery.

## When refinement cannot fix a storage violation

A dispersed arrival can fill a small forebay beyond its limit between two
valid endpoint readings. The original fixed-control replay in `refine`
kept inserting hydraulic vertices at extrema of the *same* water plan.
On the distributed week a trace grew from 169 to 52,985 reporting vertices
while the normalized operating-limit residual stayed at 7.398. The first
nonlinear dispatch inherited 52,250 vertices after coarsening.

Return to dispatch when finer replay finds a violation. Dispatch can
change the flows and still uses independent replay for acceptance.
This changes neither the feasible set nor the relaxation. Giving transport
subdivision priority over all hydraulic events was also tried. It reached
16 transport subdivisions on the week without recovering a plan in 15 s.
We retained the original refinement order.

For the distributed cases from [the comparison script](testing.md#comparing-solvers),
run `check_gap CASE.json cold 15 0.05` in separate processes. The table
compares the tree at `32fe59d` with early return using Rust 1.98.1 and
SCIP 10.0.2 on a two-CPU Linux worker. Both used the optimized development
profile, with line tables omitted for the baseline. Elapsed time includes
process startup. Peak resident memory is from Linux `wait4`.

| Hours | Previous time (s) | Early return (s) | Previous peak (MiB) | Early return (MiB) |
| --- | ---: | ---: | ---: | ---: |
| 168 | 21.48 | 15.28 | 756 | 122 |
| 168, reversed order | 21.00 | 15.15 | 756 | 108 |
| 336 | 18.02 | 7.13 | 619 | 120 |

Both versions supplied integer controls. Neither obtained a verified
schedule. The weekly and fortnight upper bounds were unchanged at
691,853 and 1,237,550 respectively. The allowance remains cooperative.

## How much water does a switch require?

A delayed change in turbine discharge can fill a small downstream reservoir
between two hourly observations. Subtracting the chord through two outer
storage observations gives a bound on the middle observation that depends
only on routed flow. The paper derives the resulting commitment inequalities
in “Storage changes from delayed arrivals”.

Run `check_gap CASE.json cold 15 0.05` on the fixed cascade from
[the comparison script](testing.md#comparing-solvers). These are individual
Linux runs with SCIP 10.0.2, Rust 1.98.1 and the optimized development
profile without application debug symbols. Times are seconds from the
start of search to the first physically verified schedule. Objectives
and bounds are the final values, rounded to whole currency units.

| Hours | Added inequalities | First verified (s) | Objective | Upper bound | Gap |
| --- | --- | ---: | ---: | ---: | ---: |
| 168 | None | 10.97 | 435,474 | 528,015 | 21.25% |
| 168 | Flow | 0.33 | 435,532 | 486,228 | 11.64% |
| 168 | Commitment | 0.17 | 435,532 | 463,277 | 6.37% |
| 336 | None | — | — | — | — |
| 336 | Flow | 0.84 | 751,909 | 858,040 | 14.12% |
| 336 | Commitment | 0.47 | 751,910 | 858,040 | 14.12% |

The original fortnight run did not supply controls within the allowance.
For the week, the first SCIP model went from 334 binary variables after
presolve to two with either formulation. Enforcing the chord bound directly
on flows left 1,793 rows. Projecting the discharge intervals onto the
commitment decisions left 1,461. In the paired prototype comparison at
`caec5b4`, the projection first verified the week and fortnight in 0.19 and
0.37 seconds. The table uses a repeat of the projection on top of `13832c1`.
The solver spent the remaining allowance tightening bounds. Neither fixed
case reached 5%. The distributed cases still had no verified schedule.

## Can the distributed forebay accept the proposed commitments?

Run `check_gap CASE.json cold 15 0.05` on the weekly and fortnight distributed
cases from [the comparison script](testing.md#comparing-solvers). At
`359a2ae` both masters shut down A and B in hour one. The downstream
machine has one constant discharge for that hour. This single hour proves
the incompatibility without relying on the nonlinear solver.

With hourly junction projection, the pre-horizon releases of 10 and 5 m³/s
give mean arrivals of 2.5 and 10/3 m³/s. The next reach mixes one quarter
of the previous 15 m³/s with three quarters of their sum. Its mean arrival
is 8.125 m³/s. The two final reaches split that rate 60/40 and spread it
over one and 2.5 hours. The total rate entering the forebay at time
`t` hours is therefore `15 − 5.225 t` during hour one.

Integration gives `V(½) = (V(0) + V(1))/2 + 2351.25` in m³. The unknown
downstream discharge cancels. With 500 m³ initially and 1,000 m³ capacity,
even allowing the same excursion on both sides requires at least
`(250 + 2351.25 − 1000)/1.5 = 1067.5` m³ of slack.

For a separate numerical check, fix each commitment and allow the full
running discharge interval in each hour. Minimize nonnegative slack on
both storage bounds at every forebay vertex, imposing only the affine
routed water balance and the initial volume. Dropping power, upstream
storage and pressure restrictions makes this a necessary-condition test.
HiGHS found zero slack on both hourly grids and 1,067.5 m³ on both first
refinements (508 and 1,228 cells). With a midpoint observation the new
assignments passed those two linear tests. Finer transport changes the
arrival law. Neither relaxed feasible point establishes a verified plan.

The one-hour test `delayed_arrival_forces_generation_only_when_the_forebay_is_too_small`
isolates the decision under a uniform delay and checks the optimal value
against the analytical solution on both sides of the shutdown threshold.

## Affine transport on the common grid

Generate the distributed cases with the [comparison script](testing.md#comparing-solvers).
Save a plan with `schedule CASE.json 15 > plan.json` and run
`check_gap CASE.json plan.json 15 0.05` in separate processes on each
build. Use the same plan for a pair. The measurements below used plans
from `4982c53` with 671 common hydraulic vertices. The week had 16
transport subdivisions and the fortnight had eight. Both used the
optimized development profile on a two-CPU Linux worker. Peak resident
memory is from Linux `wait4`. Compilation shared the worker during this
series, so the memory and model sizes are more informative than timing.

| Hours | Replayed objective | Previous peak (MiB) | New peak (MiB) | Previous gap | New gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| 168 | 356,140.49 | 1,159 | 227 | 226.00% | 225.84% |
| 336 | 616,403.16 | 523 | 235 | 277.54% | 277.44% |

The weekly model introduced 29,909 linear transfers. In instrumented
runs, substituting these through junctions reduced the number of variables
after SCIP presolve from 32,736 to 6,646. Reusing held turbine flows and
removing redundant capacity constraints left 6,644. Construction before
SCIP took 1.23, 0.37 and 0.09 seconds respectively, excluding routing
preparation and independent replay. SCIP still failed to finish the first
LP within the 15 second allowance. Dropping interior storage observations
in an experimental relaxation and switching to fast presolve also left
weak bounds at 12 seconds. Neither change is included.

Direct substitution can produce longer rows in deep river chains. In
particular, expanding shared expressions downstream of flow-dependent
delay curves increased the existing nonlinear fork and merge test from
0.26 to 15.33 seconds. Keep the shared columns for those expressions.
The analytical three-unit test checks a binding and a redundant downstream
capacity at one, eight and 32 transport subdivisions.

## Income during the first restoration

The simulation of a plan violates some limits. The first dispatch used to
move to the nearest point within them, and only then raised income. On
fourteen days of Tokke–Vinje with nominal efficiency curves this lost up to a
quarter of the income, which the time limit left no room to regain. The first
dispatch now raises income while it restores the limits. The limit of five
corrections per step was also replaced by a convergence test. Single runs on
four cores:

| Days | Gates | First verified (s) | Returned (s) | Objective |
| --- | --- | ---: | ---: | ---: |
| 14 | no choice | 19.3 → 52.6 | 61.2 → 62.1 | 12,312,251 → 12,677,604 |
| 14 | adjustable | 19.8 → 38.2 | 61.7 → 63.0 | 11,890,116 → 12,653,918 |
| 14 | listed | 17.2 → 43.6 | 63.4 → 61.7 | 9,444,386 → 12,678,466 |
| 7 | no choice | 7.3 → 15.4 | 45.6 → 45.7 | 5,775,521 → 5,773,994 |
| 7 | adjustable | 6.9 → 22.8 | 45.5 → 46.4 | 5,771,950 → 5,775,042 |
| 7 | listed | 6.9 → 13.7 | 45.6 → 45.8 | 5,768,070 → 5,775,703 |

The first schedule arrives later but is worth nearly as much as the final one.
Applying the same objective to the later repairs after refinement was tried
and dropped: they then left limits violated on finer steps, and no schedule
was verified in 45 to 60 seconds.

## One loop for income and limits

A plan's first dispatch often ended without a schedule: on fourteen days of
Tokke–Vinje, 14 of 30 plans. Two errors explained most of them. The starting
point was not simulated, so its violation could not be compared with that of a
simulated step. And missing limits, stored as 10¹⁹, became real ones when a row
was scaled. The solver now follows the [dispatch rules](dispatch-rules.md): one
loop raises income and restores limits, with fresh derivatives in every step.

Twenty cases with nominal efficiency curves, 45 and 60 seconds, four cores:
the original data and four variants with prices and inflows shifted by about
1%. Income is a share of the upper bound that each case reached.

| Days | Gates | Plans without a schedule | Median share (%) | Lowest share (%) | Median first verified (s) |
| --- | --- | ---: | ---: | ---: | ---: |
| 7 | no choice | 3 of 18 → 1 of 20 | 99.092 → 99.094 | 99.046 → 99.066 | 13.4 → 15.0 |
| 7 | listed | 1 of 16 → 0 of 17 | 99.064 → 99.095 | 99.037 → 99.047 | 14.8 → 17.2 |
| 14 | no choice | 7 of 15 → 1 of 15 | 99.036 → 99.057 | 98.865 → 99.014 | 33.5 → 45.0 |
| 14 | listed | 7 of 15 → 1 of 16 | 98.953 → 98.984 | 98.944 → 98.962 | 40.8 → 39.9 |

The three plans still without a schedule reached the time limit, two of them
within six seconds of their start. Unchanged code ran up to a
quarter slower in the later run, so times differ by that much without cause.
Compare versions by alternating runs on the same saved plans.

The same cases ran again with the version that reaches the limits from any
start (next section). Median shares were 99.093, 99.086, 99.043 and 98.975%.
Over fourteen days, 6 of 30 plans had no schedule at 60 seconds, against 2 of 30
an hour earlier with nearly the same code. The machine had become slower: the
time to the first upper bound, whose code had not changed, rose from 7.9 to 9.3
seconds (median), and to 13 in alternating runs, where both versions did
equally well. In every run the first schedule came after about five times that
time. Sixty seconds are thus barely enough for fourteen days on this machine,
and a slower one loses plans.

## Does the result depend on settings or on the start?

Each internal constant of the dispatch was multiplied and divided by four, on
three saved seven-day plans with 25 seconds each: the weight of the proximal
term, the price of a violation, the time kept for landing, the accepted share
of the predicted gain, the accuracy of the quadratic programs, the first trust
radius, its contraction, the margin for nearby limits and the first bound on
the violation. All 54 runs gave a verified schedule. Income changed by −0.037%
to +0.039%. In the previous solver a quarter of the first radius cost
5.9% on one plan, and four times that radius left another without a schedule.

The same plans were then started from other flows: every running unit at its
lowest, middle or highest. The violation at such a start is up to 800,000
times the range of a quantity, mostly in small ponds. At first none of nine
seven-day runs reached a schedule. They do since the trust radius is a share of
the distance to cover, simulated points are completed by Newton's method, and
controls stay within their limits. Difference in income from the planner's own
start, after 30 seconds (7 days) and 60 seconds (14 days, against 45 seconds
for the planner's start):

| Days | Case | Lowest | Middle | Highest |
| --- | --- | ---: | ---: | ---: |
| 7 | no choice | 0.00% | +0.02% | −0.46% |
| 7 | listed gates | −0.04% | −0.02% | −0.02% |
| 7 | no choice, shifted | −0.04% | −0.01% | −0.01% |
| 14 | no choice | −0.06% | | +0.01% |
| 14 | listed gates | | −0.01% | |

The run with −0.46% found its first schedule after 28.6 of 30 seconds. With 60
seconds it ends 0.01% below.

Eight synthetic weeks with delayed rivers, tunnels and tables kept or slightly
raised their income within 15 seconds. With flexible gates (`flex-168`), 1 of
39 plans ended without a schedule instead of 23 of 27.

## Why does the first schedule take longer over fourteen days?

Twice the days should cost about twice the time. Finding the first verified
schedule of a plan from its proposed flows took 22.5 seconds over fourteen days
and 8.6 over seven, a factor of 2.6. The quadratic programs take 60% and 45% of
it. One iteration costs 2.3 times as much, close to the factor of two in size.
The rest is 18 programs instead of 15, with 49 iterations each instead of 38.
Before that, the first two linear programs take 9 to 11 seconds over fourteen
days and about 4.5 over seven.

Each of these changes was measured in alternating runs on three saved plans per
horizon. None was adopted.

| Change | Effect |
| --- | --- |
| Reach the limits first, ignoring income | A schedule after 4 instead of 24 seconds, but with 12 to 17% less income. Two of three fourteen-day plans did not recover within 40 seconds |
| The same, with flows weighted by their value | No better |
| Accept 1% instead of 0.1% error in the first solve | 0 to 3 seconds earlier over fourteen days, up to 0.05% less income |
| No separate program for the first multipliers | 0 to 8 seconds later, mostly with slightly more income |
| Keep the active limits of the previous step | No consistent difference |
| The same, and accept steps that cross a few other limits | Over fourteen days 4 to 6 seconds earlier on two plans and 4 later on the third |
| All limits in every program | 7 to 9 seconds later over fourteen days |
| Scale prices to a common size | As many iterations, and some programs stall |
| Fewer rows for stored energy and unit power (−15%) | The first linear program takes as long as before |

A fourteen-day case on this machine therefore needs more than sixty seconds for
several plans. The remaining cost is that of solving the physics.

## What could better on/off decisions still earn?

The reported gap to the upper bound is about 0.9% on Tokke–Vinje. To see how
much of it is due to on/off decisions, every unit was allowed to run at any
fraction of an hour: no least flow, the best efficiency below the best point
and no start costs. Dispatch then needs no discrete decision.

| Days | Bound of this case | Verified income | Difference |
| --- | ---: | ---: | ---: |
| 7 | 5,859,867 | 5,814,142 | 0.79% |
| 14 | 12,854,321 | 12,762,439 | 0.72% |

The bound is thus 0.7 to 0.8% above it without any discrete decision, because
its physics is simplified. If it is as loose for the real cases, better on/off
decisions could add about 0.14% over seven and 0.18% over fourteen days. This
is an estimate, not a bound. Start costs alone are 0.40% of the weekly income.

Prices from the multipliers of the dispatch were also tried as a guide. At
these prices the best pattern of each unit follows from a dynamic program. They
promised 1%, but dispatching the 14 patterns one at a time lowered the income
in 13 cases and raised it by 40 in one. A price holds for small changes of
flow. Switching a unit for many hours changes the price itself.

Small changes were tried directly. In the best verified seven-day plan of two
cases, one start or stop moved by an hour, or one short run was removed, or one
short stop was filled. Dispatch then started from the known flows with full
physics and up to 12 seconds.

| Case | Change | Raised income | Largest gain | Largest loss |
| --- | --- | ---: | ---: | ---: |
| no choice | start or stop by an hour | 0 of 20 | | 1,724 |
| no choice | 24 shortest runs and stops | 2 of 24 | 193 | 6,543 |
| listed gates, shifted | start or stop by an hour | 0 of 9 | | 1,325 |
| listed gates, shifted | 15 shortest runs and stops | 8 of 15 | 443 | 1,210 |

Income is about 5.8 million, so the largest gain is 0.008%. The eight gains of
the last row add up to 0.03%. The same plan dispatched twice under a time limit
differed by 0.009%. Such a search would thus mostly follow the error of its own
measurements, at about ten seconds for each change, and was not added.

Planning again with the laws near the verified schedule did not help either.
The planning model values the schedule's own plan within 0.1% of its verified
income. But completing the new fractional solution lost more than the solution
had gained, and the plans it gave earned 0.01 to 0.07% less. Far from the
schedule, after about a hundred changed hours, the laws of the tunnels no longer
hold and the model undervalued a plan by more than 80%.
