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

## Current inputs

Results with the inputs that the repository now generates. The gap is that of
`check_gap` with a target of 0.1%.

| Case | Allowance (s) | Income | Gap | First schedule (s) | Elapsed (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tokke–Vinje, 15 April 2020, 7 days | 60 | 92,095 | 7.1% | 8 | 61 |
| Tokke–Vinje, 15 April 2021, 7 days | 60 | 1,692,650 | 3.6% | 18 | 64 |
| Tokke–Vinje, 10 October 2022, 7 days | 60 | 30,077,285 | 0.42% | 20 | 66 |
| Tokke–Vinje, 5 June 2023, 7 days | 60 | 33,343,937 | 0.078% | 14 | 64 |
| Tokke–Vinje, 15 March 2024, 7 days | 60 | 1,607,191 | 11% | 21 | 61 |
| Tokke–Vinje, 1 September 2024, 7 days | 60 | 5,774,974 | 0.5% | 20 | 65 |
| Tokke–Vinje, 15 April 2021, 14 days | 120 | 3,418,565 | 6.9% | 39 | 126 |
| Tokke–Vinje, 22 November 2021, 14 days | 120 | 16,294,919 | 2.9% | 58 | 144 |
| Tokke–Vinje, 10 October 2022, 14 days | 120 | 47,810,207 | 0.43% | 47 | 131 |
| Tokke–Vinje, 5 June 2023, 14 days | 120 | 65,848,825 | 0.25% | 41 | 132 |
| Tokke–Vinje, 15 March 2024, 14 days | 120 | 3,387,304 | 11% | 57 | 136 |
| Tokke–Vinje, 1 September 2024, 14 days | 120 | 12,685,618 | 0.57% | 40 | 140 |

The synthetic cases are from an earlier version:

| Case | Allowance (s) | Income | Gap | First schedule (s) |
| --- | ---: | ---: | ---: | ---: |
| `fixed`, 7 days | 15 | 494,524 | 0.79% | 0.8 |
| `distributed`, 7 days | 15 | 493,731 | 0.95% | 1.4 |
| `joined-lakes`, 7 days | 15 | 462,267 | 0.11% | 0.3 |
| `shared-tunnel`, 7 days | 15 | 967,781 | 0.07% | 0.7 |
| `river-lakes`, 7 days | 15 | 540,760 | 0.08% | 0.9 |
| `adjustable-gates`, 7 days | 15 | 599,925 | 2.26% | 0.7 |
| `small-forebay`, 7 days | 15 | 435,542 | 4.24% | 0.5 |
| `small-forebay-distributed`, 7 days | 15 | 447,428 | 6.67% | 4.1 |

The gap is that of the time steps of the case, and six of the twelve schedules
miss a limit on them, so there it contains the error of the time steps. The time
limit is overrun by up to 24 seconds, since a linear program cannot be interrupted.

Runs vary. Income differed by 1.7% between two runs of April 2020 for seven days, and
by 1.5% between two of April 2021 for fourteen: the threads finish in another order,
and another plan is found. Before, a plan on finer time steps
started the search again on these steps for the whole watercourse. On fourteen
days its linear programs grew tenfold, and October 2022 and November 2021 got no
answer within 210 seconds.

The first linear program bounds the flow of a passage by a few planes. It counted
on up to 140 m³/s from Totak to Våmarvatn in January, where the tunnel
carries 87 m³/s, and the simulated Våmarvatn fell far below its floor. Two
changes help. The laws that guide a plan are written again near possible flows
(`completion.rs`); without this, the January week got no schedule in 60 seconds.
And the first planes also touch the law where the two levels nearly meet, where the
flow changes most (`bound/passages.rs`). Results without and with these points:

| Case | Allowance (s) | Income without | Income with |
| --- | ---: | ---: | ---: |
| 15 January 2024, 7 days | 75–150 | 3,797,577–4,078,151 | 4,019,942–4,071,550 |
| 15 April 2020, 7 days | 75–100 | 72,956 | 82,816 |
| The same | 150 | 92,512 | 92,692 |
| 15 March 2024, 7 days | 75 | 1,607,830 | 1,613,330 |
| The same | 100–240 | 1,681,180 | 1,613,330 |
| 15 January 2024, 2 days | 45 | 1,102,699 | 1,094,267 |

In March the search does not find the plan that needs finer steps, with any
allowance up to 240 seconds.

The winter starts gave no schedule before. Våmarvatn is then nearly empty, and
the best plans draw it down to its lowest level. Its inflow through the open
tunnel from Totak depends on the time steps, so finer steps showed it some
cubic metres below that level and every plan was rejected. Limits on storage,
tunnel flow and intake head now move inward by such differences, as limits on
power did. In a four-hour case with a lake that can be emptied, income rose from
1,965 to 3,601.

The January and March gaps were 13–18% while the bound had no flow law for the
tunnel from Totak to Våmarvatn, whose far mouth is above the water. The
tunnel may carry 246 m³/s, but the head drives about 80 m³/s. The better law also
raised income by 3–4% in January, because plans are rounded solutions of
the same relaxation.

The April 2020 gap had another cause: prices are close to the value of the stored
water, and the plan ran several units at a loss. In a linear program of this
size the tree search does not get past its first node, so nothing corrected the
rounding. Plans are now improved by switching the states that raise income
(`completion.rs`). That raised the income of this week from 83,205 to 93,702
and closed most of the gap. In the March week it raised income from 1,616,944
to 1,669,008. The September and May weeks lost about 0.1%, because their
rounded plans are already good and the improvement takes time from dispatch.

### What the remaining gaps consist of

`objective_bound` with the scope `ScheduleUnitCommitment` keeps the on/off plan of
the best schedule. The gap that remains comes from the simplified physics of the
bound or from flows that dispatch did not improve. No search over plans can
close it. The bound had 40 seconds, and 25 in March.

| Tokke–Vinje case | Allowance (s) | Gap | Gap with the plan kept | Difference |
| --- | ---: | ---: | ---: | ---: |
| 15 April 2020, 7 days | 100 | 5.0% | 1.8% | 3.2% |
| 15 March 2024, 7 days | 100 | 6.4% | 3.8% | 2.6% |
| 15 April 2021, 7 days | 45 | 6.4% | 2.3% | 4.1% |
| 15 January 2024, 2 days | 30 | 3.2% | 2.0% | 1.2% |
| 1 September 2024, 7 days | 45 | 0.8% | 0.4% | 0.4% |

The difference is the most that better plans and branching could close together.

In March, most of the gap with the plan kept comes from water that the bound
sends uphill through an open tunnel, from Totak to the higher Våmarvatn. This
raises the head of the Vinje plant. The bound used to limit such flow to zero or
more, although the water must run back. Requiring the return flow reduced the gap
of that week from 7.2% to 6.4%, and with the plan kept from 5.1% to 3.8%. The
other weeks changed by 0.2 percentage points or less. About 33 of the 39 million
m³ of uphill flow remain, because the levels can range over several metres and
the lines above the flow law are loose over such a range. Narrower ranges of
volume, from the rule that a tunnel cannot lift a lake above its supplier,
changed no bound and were not kept.

A pipe that ends at turbines returns no water. We tried to narrow each tunnel
flow to what its junctions can balance (commit 58ee196, not merged). That lowered the bounds of the
March 2024, April 2020 and April 2021 weeks by 0.2 to 0.3%, at no cost in time.
Their income changed by -0.4%, -0.5 to -1.0% and -0.1%. Small changes of the
linear programs lead to other on/off plans, whose incomes differ by this much.

The tree search does nothing on the week-long cases. For April 2020 its first
linear program, with 47,000 columns and 138,000 rows, took 184 seconds and
85,000 simplex iterations. After 464 seconds it was still at the first node and
the bound had not changed. The interior-point solver needs 2–7 seconds for such a
program, but cannot start from the solution of a neighbouring node.

An experiment took the tunnel and unit laws again near the dispatched trajectory
of an improved plan, improved it once more, and repeated this while income rose.
With 120–135 seconds, the income of the April 2020, April 2021, March and
September weeks was the same as without it. It was not kept.

The sections below were measured before these inputs changed. Their
Tokke–Vinje cases have the previous inflow scaling, and their two cascades are
the present `small-forebay` cases. The files of the other four synthetic cases
were not kept, so those rows cannot be reproduced. The present
`joined-lakes`, `shared-tunnel`, `river-lakes` and `adjustable-gates` cases
have the same kinds of watercourse but other data.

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
| Partly full, 7 days, water worth more in the deep lake | 0.3 | 129,323 | 0.97% |
| Partly full, 7 days, worth more in the shallow lake | 0.3 | 128,106 | 1.98% |
| Filling, 7 days | 0.3 | 141,538 | 0.64% |
| Always full, 7 days | 0.3 | 190,888 | 0.28% |
| Mixed, 7 days | 0.7 | 541,564 | 0.47% |
| Mixed, 7 days, listed gate positions | 1.3 | 541,584 | 0.61% |
| Mixed, 14 days, filling | 1.0 | 1,082,353 | 0.46% |

The always full case has the same income to 0.01% and the same gap as a tunnel
with the equivalent loss factor. The gap of a partly full passage comes from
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
earned more than the bound. One missed the best plan by more than 0.2%, by
2.5%. It did not try the best plan in time, and its bound was too loose to point
there. With ten seconds one of two earlier runs found it.

## Time

The first verified schedule of Tokke–Vinje takes about 15 seconds over seven
days and 40 over fourteen. Two linear programs take 5 and 10 seconds of that.
Most of the rest are quadratic programs of the dispatch. Over fourteen days
one iteration costs twice as much, and half as many again are needed. Sixty
seconds are barely enough there.

## Small ponds below delayed rivers

The bundled cascade was run for seven days with one hour of delay in every
river, so that water needs three hours to a pond of 1,000 m³, and with ponds up
to a thousand times as large over the same levels. Plans are bounded on common
steps, for 15 seconds before and 8 now.

| Case | Income before | Income now | Gap now |
| --- | --- | --- | --- |
| One-hour delays, 1,000 m³ | no schedule | 534,081 | 1.4% |
| Original delays, 1,000 m³ | 435,485 | 435,485 | 4.6% |
| Original delays, 10,000 m³ | 394,304 | 545,712 | 1.5% |
| Spread-out delays, 1,000 m³ | 417,807 | 417,807 | 14.6% |

The larger pond earned less before, although it can follow every plan of the
smaller one. Plans were rounded before their simulation, which filled the pond
far beyond its size, and no plan obeyed the laws written near such levels.

Another pond must keep the unit above it running, because the water of the last
half hour would arrive after the pond is empty. Fixing one decision after the
other never finds this. SCIP's own searches for plans did, within a second or
two, and a separate planner for water alone found plans for the spread-out
delays. Both are gone. The completion of a plan now
[learns from each contradiction](https://doi.org/10.1016/j.disopt.2006.10.006),
which serves every watercourse in the same way. After a contradiction it
continues from the point nearest to the failed plan, as the
[feasibility pump](https://doi.org/10.1007/s10107-004-0570-3) does. Continuing
from the best income instead took up to 27 seconds to the first schedule.

The table compares both on the pond of 1,000 m³ with spread-out delays, over
seven days and with 15 seconds for each run. Five cases have random prices and
inflows. The first schedule comes later than from the planner, but earns more.

| Prices and inflows | Income before | Income now | First schedule before | now |
| --- | --- | --- | --- | --- |
| Original | 417,807 | 443,314 | 0.5 s | 3.2 s |
| Random 1 | 413,284 | 424,412 | 0.6 s | 2.3 s |
| Random 2 | 379,414 | 390,274 | 0.7 s | 5.4 s |
| Random 3 | 388,146 | 405,210 | 0.7 s | 2.5 s |
| Random 4 | 460,111 | 481,355 | 0.6 s | 4.8 s |
| Random 5 | 418,152 | 437,496 | 0.7 s | 4.3 s |

Over six days with the original prices, income is 0.4% lower than before.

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

## Clarabel instead of PIQP

Both are interior-point solvers. PIQP stores a row `l ≤ g·x ≤ u` as one row and
the limits of a variable as none. Clarabel stores a row for every finite limit.
It got the same programs in a form that suits it better:

| Change | Effect |
| --- | --- |
| Pass a step in units of the trust radius, with prices in units of the penalty | 8 instead of 17 iterations per quadratic program over seven days with a fixed tunnel, 11 instead of 18 with distributed flow. 148 programs that used to end without an optimum now reach it. No effect while the radius is one |
| Store the level that many lines around a curve share as one variable, and leave out lines that are no edge | Up to 20% less time in linear programs |
| Leave out limits of a variable that follow from a row | 10 to 17% less time in quadratic programs |
| Count the lower and the upper limit of a row separately, with a slack only where the limit is violated | 6 and 24% less time in the first dispatch of two Tokke–Vinje weeks |
| Ask for rows as exact as the optimum needs | 10% less time in linear programs |

Time to the first verified schedule, with the two versions run in turn:

| Watercourses | PIQP | Clarabel | Geometric mean of the ratios |
| --- | --- | --- | --- |
| Eight synthetic, 7 days | 7.6 s | 6.8 s | 1.01 |
| Seven synthetic, 14 days | 9.6 s | 8.0 s | 0.92 |
| Ten Tokke–Vinje weeks | 118.4 s | 145.0 s | 1.26 |

The sums leave out a case in which one version found no schedule in time:
neither did for `small-forebay-distributed` over 14 days, and only Clarabel did
for March 2024. Each case ran once. Incomes differ by at most 0.5%, in both
directions. The April 2020 week has the largest ratio, 2.2. PIQP returned a
schedule from an early plan there, Clarabel from a later one.

On Tokke–Vinje the linear programs take about as long as with PIQP. The first
dispatch takes 1.5 to 1.6 times as long, with 6 to 8% more iterations. On
recorded programs with equal iteration counts, one iteration takes 10.1 instead
of 6.5 ms:

| Part of an iteration | PIQP | Clarabel | Reason |
| --- | --- | --- | --- |
| Factorization | 3.1 ms | 4.0 ms | Each limit adds a row to the matrix |
| Triangular solves | 0.9 ms | 1.7 ms | Three instead of two for each iteration, with longer vectors |
| Vector operations | 2.5 ms | 4.4 ms | 27,000 to 33,000 limits, most of them of single variables, for about 12,000 variables |

A dispatch step limits every variable to the trust region, so these rows belong
to the problem. The solver could treat them without rows, but its published
version has no such interface. These did not help:

| Idea | Result |
| --- | --- |
| Start linear programs with few rows, or quadratic programs with few limits of variables | The extra rounds cost as much as they save, since an interior-point solver cannot start from the previous optimum |
| Eliminate fewer equations | Slower |
| The multithreaded factorization `faer` | 44.8 instead of 16.0 s for the Tokke–Vinje linear programs |
| Other orders of rows and columns | 10% faster or slower, without a pattern |
| Rescale linear programs | Slower |
| Looser tolerances in quadratic programs | At most 15% on Tokke–Vinje, but stored volumes need the present ones |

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
| Keep every processor busy with new plans near the latest linear program | Up to 11% less income in the April 2020 week and 5% or more in two days of March 2024. The processors also solve these programs, and more plans leave less time for each |
| Remember the dispatched plans when the search starts again on finer steps | The best plan of a small watercourse in 11 instead of 10 of 14 runs, which is within the variation between runs |
| Bound over time how far a tunnel can lift a lake above its supplier | The bound of the March 2024 week fell by 0.4%, those of four other cases by 0.07% at most. Most linear programs took up to twice as long |
| Narrow the volumes again with the prices of the final linear program, as if the best income were known from the start | The bound of the March 2024 week fell by 0.4%, and by 0.03% more the next time |
| Tighten flow ranges by [auxiliary optimizations](https://doi.org/10.1007/s10898-016-0450-4) | 60 seconds without narrowing the main tunnel |

Dispatch once restarted from the lowest discharge when it could not reach the
limits, and from a verified schedule when it could not return to them. Both only
covered for a flaw: a step could break the power law to obey a power limit, and
the simulation then undid it. With that corrected, 4,176 fixed on/off plans of
78 random watercourses give the same schedules without the restarts, five more
plans get one, and the solves take a fifth less time.

One known weakness remains. A dispatch can end where every small change raises
the violation, although a schedule exists elsewhere. This happens for a lake
whose level falls 50 m over 18,000 m³ within an hour. At high flow the lake below
stays full, at low flow it drains and the head rises, and only the lowest flows
obey the power limit. The restart from the lowest discharge found them.
