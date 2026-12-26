# Solver benchmarks

What the solver achieves, how much that depends on inputs and settings, and
which ideas did not help. Income and bounds are in currency units, times in
seconds. Each number is one run on four cores, and unchanged code can take a
quarter longer from one hour to the next. Compare versions by alternating runs
on the same files.

## Reproduction

Generate the synthetic cases with the [comparison script](testing.md#comparing-solvers)
and the real watercourse with the [Tokke–Vinje importer](../examples/tokke_vinje/README.md),
starting on 2024-09-01 at 00:00 UTC. Then

```sh
cargo build --release --example check_gap --example schedule
target/release/examples/schedule case.json 45 > /tmp/plan.json
target/release/examples/check_gap case.json cold 45 0.001
target/release/examples/check_gap case.json /tmp/plan.json 45 0.001
```

`schedule` returns the best verified schedule. `check_gap` also bounds the
income of every other schedule and prints the gap between the two, for a cold
search or for a saved schedule. It exits unsuccessfully when the gap exceeds
its last argument. Plans are dispatched in parallel beside the search, so the
times it prints do not add up to `elapsed`.

## Comparison with the previous search

The previous version (commit `027d57c`) proposed on/off plans with a linear
model and dispatched them one after another. Both versions used the same
toolchain, input files and allowance.

Income of the returned schedule:

| Case | Allowance (s) | Previous | Now | Change |
| --- | ---: | ---: | ---: | ---: |
| Tokke–Vinje, 7 days, previous import | 45 | 5,930,290 | 5,992,333 | +1.0% |
| Tokke–Vinje, 7 days | 45 | 4,448,779 | 5,775,273 | +30% |
| The same, listed gate positions | 45 | 3,832,320 | 5,776,254 | +51% |
| Tokke–Vinje, 14 days | 60 | 8,085,098 | 12,682,606 | +57% |
| The same, listed gate positions | 60 | no schedule | 12,678,317 | |
| Two joined lakes, 7 days | 15 | 442,519 | 445,215 | +0.6% |
| One lake with a tunnel and four units, 7 days | 15 | 446,858 | 450,008 | +0.7% |
| Adjustable gates, 7 days | 15 | 536,608 | 547,110 | +2.0% |
| Cascade with fixed delay, 7 days | 15 | 435,533 | 435,486 | −0.01% |
| Cascade with spread-out delay, 7 days | 15 | 417,808 | 417,807 | 0.00% |

The first row is the fairest comparison on the real watercourse. The current
import adds spillways, bypasses, transfer costs and nominal efficiency curves,
and the previous search returned poor schedules for it. That search stopped by
itself after 2 to 11 seconds on the synthetic cases. The present one continues
until it proves the gap or the time is up.

Gap to the upper bound, with a target of 0.1%:

| Case | Allowance (s) | Previous | Now |
| --- | ---: | ---: | ---: |
| Tokke–Vinje, 7 days | 45 | no schedule | 0.62% |
| Two joined lakes, 7 days | 15 | 5.77% | 0.78% |
| One lake with a tunnel and four units, 7 days | 15 | 28.1% | 0.36% |
| Three lakes joined by rivers, 7 days | 15 | 4.81% | 0.43% |
| Adjustable gates, 7 days | 15 | 5.36% | 1.37% |
| Cascade with fixed delay, 7 days | 15 | 8.44% | 4.31% |
| Cascade with spread-out delay, 7 days | 15 | 17.3% | 14.2% |

Tokke–Vinje over fourteen days reaches a gap of 1.51% in 90 seconds.


## Partly full passages

A shallow lake feeds a deep one through 2 km of 5 m × 5 m tunnel with a gate
after 800 m, and a station of 60 m³/s draws from the deep lake. In the mixed
case an upper lake with its own station releases into a river that reaches the
shallow lake after 5 hours. Hourly prices, 10 s for the first four rows and
20 s for the others, the latter on two cores:

| Case | First plan (s) | Income | Gap |
| --- | ---: | ---: | ---: |
| Partly full, 7 days, water worth more in the deep lake | 0.4 | 129,358 | 0.93% |
| Partly full, 7 days, worth more in the shallow lake | 0.3 | 128,106 | 1.98% |
| Filling, 7 days | 0.4 | 141,529 | 0.65% |
| Always full, 7 days | 0.4 | 190,885 | 0.28% |
| Mixed, 7 days | 0.6 | 541,536 | 0.48% |
| Mixed, 7 days, listed gate positions | 1.1 | 541,540 | 0.62% |
| Mixed, 14 days, filling | 1.1 | 1,082,270 | 0.46% |

The always full case has the same income to 0.01% and the same gap as a tunnel
with the equivalent `loss_factor`. The gap of a partly full passage comes from
planes over the reachable levels. Letting each lake drain only as fast as its
own falling level allows was decisive: over one day it reduced the gap from 1.6%
to 0.05% in the first case and from 2.0% to 0.3% in the second.

## Robustness

**Settings.** Each of nine internal constants of the dispatch was multiplied
and divided by four on three saved seven-day plans of Tokke–Vinje, with 25
seconds each. All 54 runs gave a verified schedule, and income changed by
−0.037% to +0.039%. In the previous solver a quarter of the first step length
cost 5.9% on one plan, and four times that length left another without a
schedule.

**Input.** Twenty Tokke–Vinje cases, the original data and four variants with
prices and inflows shifted by about 1%, gave a schedule for 36 of 37 plans
over seven days and 29 of 31 over fourteen. The others ran out of time. Income
was within 1.0% of each case's upper bound over seven days and 1.1% over
fourteen.

**Start.** The same plans were dispatched from other flows, with every running
unit at its lowest, middle or highest. Income differed by at most 0.06% from
the planner's own start, except one run that found its first schedule after
28.6 of 30 seconds and lost 0.46%. With 60 seconds it lost 0.01%.

**Upper bound.** In 427 random cases with two or three units and two or three
hours, every on/off plan was also dispatched on its own. No plan earned more
than the bound. Within two seconds, `solve_with_gap` missed the best plan by
more than 0.2% in 14 cases, by up to a third.

The present version was run on 132 such cases. All gave a schedule, and none
earned more than the bound. Two missed the best plan by more than 0.2%, by 1.6%
and 2.5%. In the first, dispatch of the same on/off plan ended in another local
optimum. The second did not try the best plan in time, and its bound was too
loose to point there. With ten seconds one of two runs found it.

## Time

The first verified schedule of Tokke–Vinje takes about 15 seconds over seven
days and 40 over fourteen. Two linear programs take 5 and 10 seconds of that.
Most of the rest are quadratic programs of the dispatch. Over fourteen days
one iteration costs twice as much, and half as many again are needed. Sixty
seconds are barely enough there.

## Where the gap comes from

Most of the gap on Tokke–Vinje is due to the simplified physics of the bound,
not to on/off decisions. When every unit may run for any fraction of an hour
and starts cost nothing, no discrete decision is left, and the bound is still
0.79% above the verified income over seven days and 0.72% over fourteen.

Much of it comes from the ranges of lake levels. The bound treats flow times
head more loosely the wider the range is, and river capacities would let some
lakes fill or empty within hours. Restricting every level to 3 m around a
schedule, which is not a valid bound, lowered the gap over seven days from
1.05% to 0.60%, and 1 m to 0.48%. The ranges that a better schedule can afford
are provable from row prices. Bounding on these lowers the gap from 1.11% to
0.81% in 45 seconds. A second narrowing gained less than 0.01%.

Tunnel capacities allow far larger head losses than the units ever cause. Head
ranges of tunnel junctions that follow from their water balance lower the gap
further to 0.74%, and that of the two joined lakes from 1.07% to 0.78%.

Better decisions are hard to find by small changes. Moving a start or stop by
an hour, or removing one short run or stop, raised the income of the best
seven-day schedules in 10 of 68 trials, by 0.008% at most. Each trial took
about ten seconds.

## What did not help

| Idea | Result |
| --- | --- |
| Reach the limits first, then raise income | First schedule after 4 instead of 24 seconds over fourteen days, with 12 to 17% less income. Two of three plans did not recover |
| Accept 1% instead of 0.1% error in the first solve | At most 3 seconds earlier, up to 0.05% less income |
| Keep the active limits of the previous step | No consistent difference |
| Keep all limits in every quadratic program | 7 to 9 seconds later over fourteen days |
| Fewer initial rows for stored energy and unit power (−15%) | The first linear program takes as long as before |
| Choose on/off plans from the multipliers of a dispatch | Promised 1%, but lowered income in 13 of 14 trials. A price holds for small changes of flow only |
| Plan again with the laws near a verified schedule | 0.01 to 0.07% less income |
| Tighten flow ranges by [auxiliary optimizations](https://doi.org/10.1007/s10898-016-0450-4) | 60 seconds without narrowing the main tunnel |

Three parts look like special cases but are needed. Without the restart from
the lowest discharge, or without the restart from a verified schedule, some
dispatches miss limits that depend on the level. Without the separate water
planner, the cascade with spread-out delays gets no schedule in 15 seconds.
