# Solver benchmarks

What the solver achieves, how much that depends on inputs and settings, and
which ideas did not help. Earlier measurements are in the git history. Income and bounds are in currency units, times in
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

The gap is measured on the time steps of the case. Six of the twelve schedules
miss a limit on those steps, so their gap includes the time-step error. In these
runs the time limit was overrun by up to 24 seconds, before linear and quadratic
programs received the deadline and stopped between Newton steps. Income varies
by up to 1.7% between repeated runs, because threads finish in a different order
and another plan is found.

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
In March most of it comes from water that the bound sends uphill through the open
tunnel from Totak to the higher Våmarvatn, which raises the head of the Vinje
plant. The lines above the tunnel law are loose while the levels can range over
several metres.

Most of the remaining gap is due to the simplified physics of the bound rather
than on/off decisions: with every unit free to run for any fraction of an hour
and no start costs, the bound is still 0.79% above the verified income over
seven days. Restricting levels to 3 m around a schedule, which is not a valid
bound, lowers the seven-day gap from 1.05% to 0.60%. The level ranges that a
better schedule can afford follow from row prices and are used.

The tree search does not get past its first node on week-long cases: for April
2020 the first linear program (47,000 columns, 138,000 rows) took 184 seconds of
simplex. The interior-point solver needs 2–7 seconds but cannot warm-start a
neighbouring node.

### Dividing flows, heads and volumes until the gap closes

The search used to leave a complete on/off plan once dispatch had valued it, and
the loose bound of that plan stayed in the reported gap for good. More time did
not help: between 60 and 300 seconds the gaps of the 24-hour cases moved by
0.003 percentage points at most.

The search now keeps dividing the ranges of flows, heads and volumes below a
complete plan, and draws the planes around each product, the turbine power, the
friction law and the level curve again on the ranges of the node. The root also
narrows each range to what a schedule better than the target can reach (two
linear programs per range). Two runs each with 25 seconds and a target of
0.01%, old and new version side by side on two cores each:

| Case, 24 hours | Gap before | Gap now | Time to close (s) |
| --- | ---: | ---: | ---: |
| `joined-lakes` | 0.025% | 0.010% | 1 |
| `shared-tunnel` | 0.011% | 0.010% | 5 |
| `small-forebay` | 0.40% | 0.010% | 6–8 |
| `mixed-valley` | 0.055% | 0.010% | 10 |
| `adjustable-gates` | 0.75% | 0.63% | not closed |
| Tokke–Vinje, 10 October 2022 | 0.31% | 0.16–0.28% | not closed |

All that close do so at the root, so narrowing the ranges matters more there
than the tree. What each part contributed:

- Closer planes and division alone left `small-forebay` at 0.39%. Narrowing
  brought 0.26%, and the friction and level laws closed the rest. The relaxation
  had the same flows as the schedule, but 0.5% more power from an intake whose
  head it overstated.
- Dividing the law with the largest error chose badly. The error times the
  multipliers of the law's rows in the linear program chooses better.
- `adjustable-gates` still improves with time (0.58% after 120 seconds), but
  slowly: two lakes feed one fork, and dozens of laws overstate 2–3% of the gap
  each, so that no single division matters.
- Over seven days with 60 seconds there is no clear gain, since narrowing hardly
  shrinks a range and few nodes are reached: `small-forebay` 3.76% → 3.80%,
  `mixed-valley` 0.113% → 0.109%, Tokke–Vinje in October 2022 0.359% → 0.355%,
  `adjustable-gates` 2.27% → 2.37%.

Known costs:

- On `adjustable-gates` the search finds less income than before, 0.016% over 24
  hours and 0.11–0.14% over seven days.
- On the four-hour cascade of the rolling-horizon tests one solve now uses its
  whole minute instead of one second. Laws outside the tree hold 63% of the gap
  there, so division cannot close it. The search gives up on a complete plan at
  once only when the divided laws explain less than a quarter of its gap. In
  twelve cases this share was 33% or more where division helped and 15% or less
  where it did not.

- A search that proves its gap earlier also stops earlier. Two equal cases then
  returned incomes 0.011% apart, within the default gap of 0.1%, where both used
  to run on to the same schedule. Request a smaller gap to compare incomes.

A wrong plane would also close a gap. To look for one, the target was set
slightly below the income of a schedule already found. The bound of the tree must
then never fall below that schedule's income on the steps of the case. It held in
56 runs: 55 random variants of the synthetic cases over two to eight hours, and
one day of Tokke–Vinje. Compare with the income on the steps of the case: income
on finer steps can exceed the bound without any error.

### Days searched on their own

One tree over a week is too large, so `objective_bound` now searches each day by
itself. The row prices of the week's linear program share the income between the
days, and the results add up to a bound for the week (`windows.rs`). Gaps of one
saved schedule per case, 60 seconds each, in one to three runs per version:

| Case, 7 days | Whole week | Single days |
| --- | ---: | ---: |
| `small-forebay` | 2.92% | 2.39–2.42% |
| `adjustable-gates` | 2.35% | 1.97% |
| `mixed-valley` | 0.110% | 0.078–0.081% |
| Tokke–Vinje, October 2022 | 0.3575% | 0.3571% |

The whole-week search does not improve on its linear program within this time;
100 seconds gave `small-forebay` the same 2.92%.

- Tokke–Vinje gains nothing, not even with 85 seconds per day. One day still has
  about 27,000 rows, the search reaches some 30 nodes in 25 seconds, and
  narrowing the ranges at the root shrinks none of the sampled ones.
- More time helps slowly. An early version closed `small-forebay` to 2.70% with
  6 seconds per day, 2.45% with 25 and 2.31% with 50.
- With the volumes at the start of each day held within 2% of the schedule's,
  which is no bound, `small-forebay` still kept 1.6% where the free volumes left
  2.6%. Most of the gap is thus error within the days, under the prices used.

What did not help, on `small-forebay` over seven days:

| Idea | Result |
| --- | --- |
| Prices from a linear program with all ranges cut to 2% or 10% around the schedule | 2.8–3.8% instead of 2.3–2.7% with the prices of the ordinary program; also worse on `mixed-valley` and `adjustable-gates` |
| Price part of the water between days by its energy, `Ψ(V)`, instead of its volume | 2.6–2.8%, no consistent gain |
| Add the windows' results as rows, solve for new prices and search again | The same prices come back, since the new rows only repeat the old ones |
| Windows of 48 hours | 2.78% with 40 seconds per window |
| Let windows include 6 hours of rows and laws of their neighbours | 2.94% instead of 2.70% in equal time |
| A target for each day from the schedule's own income there | As good as an equal share of the excess, but took 9 of 60 seconds on Tokke–Vinje |
| Fix the columns that a window does not use | Within the variation between runs, and wrong if a law still needs one |

To look for a bound that is too low, 55 random cases of two to eight hours were
split into windows of one and two hours, with targets below the income of a known
schedule. The sum of the windows never fell below that income in the 92 runs with
more than one window. It often came close: from 2.6% to 0.02% above it in one case.

`solve` with a requested gap reaches this stage only if its search for plans ends
before the time limit. Call `objective_bound` afterwards instead. Sharing the time
limit between the two was not tried, as it leaves less time to raise income.

Better prices would need a method that compares the volumes the days choose at
their common ends and corrects the prices, which costs a full round of searches
per step.

### Least flows met by whole units

A river below a plant often needs a least flow, which a running unit supplies and
a bypass must supply otherwise. The linear programs avoided the bypass by running
the unit for a fraction of every hour. One row per limit now forbids it
(`minimums.rs`): `bypass ≥ r (1 − on)` for one unit and a least flow `r`.

One day of Tokke–Vinje showed the cause. For 10 October 2022 the gap was 0.14%, but
0.008% with the schedule's on/off plan kept, so the physics was not to blame. Lio
ran at about 0.6 for ten hours to help supply the 14 m³/s that Vest-Vassdraget needs. The added
rows lower the first linear program's bound by 0.09%.

`check_gap` without a known schedule, old and new version side by side on two
cores each. The three spring weeks ran twice with the same results:

| Tokke–Vinje case | Allowance (s) | Gap before | Gap now | Income |
| --- | ---: | ---: | ---: | ---: |
| 15 April 2020, 7 days | 60 | 16.2% | 13.6% | +0.5% |
| 15 March 2024, 7 days | 60 | 11.0% | 8.1% | +2.2% |
| 15 April 2021, 7 days | 60 | 8.2% | 4.9% | +2.3% |
| 16 January 2023, 1 day | 25 | 3.3% | 2.2% | +0.08% |
| 10 October 2022, 1 day | 40 | 0.126% | 0.023–0.027% | +0.004% |
| 16 October 2023, 1 day | 25 | 0.31% | 0.29% | equal |
| 11 July 2022, 1 day | 25 | 0.35% | 0.35% | equal |
| 5 June 2023, 1 day | 25 | 0.16% | 0.16% | equal |

- The gain is largest where little water flows. In June 2023 the week's bound did
  not change at all.
- For the week of 10 October 2022, `objective_bound` with 60 seconds gives 0.327%
  instead of 0.357% for a saved schedule. `check_gap` gave a 0.03% lower bound,
  but 0.07% less income in its single run.
- The one day still does not close: 0.018% after 420 seconds. The units of Vinje,
  Songa and Kjela remain fractional in the hours of highest price.
- The synthetic 24-hour cases have no such limits and did not change.

SCIP's own cuts lead to the same rows, but only if its presolve may replace
columns by sums of others (`presolving/donotaggr` off). The search forbids that
so that it can read the ranges of volumes. With it forbidden, SCIP found no cuts at any
separation setting, and the gap stayed at 0.12–0.14%. Adding the rows to the model
serves the linear programs before the search too.

Also tried on that day, without a clear gain: no narrowing of ranges at the root
(0.126%), and SCIP's fast (0.124%), default (0.132%) and aggressive (0.31%, still
at the root after 40 seconds) separation. HiGHS on the root's linear rows left
0.09% after 50 seconds, before the new rows.

The bound stayed above known income in 111 runs with targets below that income. Of
these, 54 were random cases with a least flow or power, with and without a price,
and all of them used the new rows.

With two cores only one starting plan is developed over a week, which accounts for most of
the gaps in the table. On four cores this version reached 2.8%, 6.6% and 2.2% in
45 seconds for the three spring weeks.

### Friction and flows of running machines

The spring weeks are dry, so machines run briefly and at part load. The
multipliers of the linear program show which laws carry the gap to a schedule: turbine
power 28–40%, products of flow and head about 20%, tunnel friction 19%. The
last two were loose because half a machine could run with half the flow, at an
eighth of the friction instead of half. Water moves in a penstock only while a
machine behind it runs, so the friction tangents and the products now know
the state of these machines (`energy.rs`). `objective_bound` for one saved schedule
per week, 30–45 seconds on two cores:

| Tokke–Vinje, 7 days | Before | + friction | + products | + volumes again | Plan kept, before | Plan kept, now |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 April 2020 | 2.28% | 2.06% | 2.01% | 2.01% | 0.40% | 0.32% |
| 15 March 2024 | 4.77% | 4.49% | 4.41% | 4.24% | 3.14% | 2.53% |
| 15 April 2021 | 1.61% | 1.44% | 1.27% | 1.23% | 0.66% | 0.45% |

The last step narrows the reachable volumes again with the prices of the closer
program. It also needed the cut rounds to stop once they gain little: with no
requested gap, seven of ten rounds in March gained 13 of 73,000 and
used half of the time.

`check_gap` without a known schedule. The weeks used four cores and 45 seconds, and a
second round gave the same incomes. The days used two cores and 20 seconds, side by side:

| Tokke–Vinje case | Gap before | Gap now | Income |
| --- | ---: | ---: | ---: |
| 15 April 2020, 7 days | 2.80% | 2.34% | +0.005% |
| 15 March 2024, 7 days | 6.58% | 5.45% | +0.62% |
| 15 April 2021, 7 days | 2.16% | 1.38% | +0.25% |
| 10 October 2022, 1 day | 0.029–0.038% | 0.010%, closed in 16–18 s | +0.0002–0.007% |
| 16 January 2023, 1 day | 2.18% | 1.24% | +0.09% |
| 16 October 2023, 1 day | 0.29% | 0.26% | equal |
| 11 July 2022, 1 day | 0.35% | 0.33% | equal |
| 5 June 2023, 1 day | 0.16% | 0.13% | +0.002% |

- On two cores the three weeks earned 0.4%, 1.1% and 1.1% less than before, although
  their upper bounds fell by 0.4–0.5%. A single starting plan decides the income there.
- Synthetic weeks, 30 seconds: `small-forebay` 4.0% → 2.9%, `mixed-valley` 0.110% →
  0.102%, `adjustable-gates` unchanged. Of the synthetic days, `shared-tunnel`
  took 7–9 instead of 4–6 seconds to close, and the others were equal.
- After this the largest part in March is Førsvatn, whose level may lie anywhere
  between 828 and 883 m, since a river could empty Langesæ into it.
- `objective_bound` for a known March schedule ends 1.8% below the bound of
  `check_gap`, whose search starts without an income and so cannot narrow the
  volumes. Narrowing them once it has found one was not tried.

To look for a bound that is too low, `objective_bound` was told that a known schedule earns
0.1% or 2% less than it does, for 55 random cases. This found an
older error. For the coupled equations we asked SCIP for a feasibility tolerance of
1e-9, which its linear programs reach only just. It then cut off the known schedule or
stopped with an error:

| Tolerance for the coupled equations | Correct of 110 | Median gap |
| --- | ---: | ---: |
| 1e-9 (before) | 107 | 0.0051% |
| 1e-8 | 108 | 0.0044% |
| 1e-7 | 110 | 0.0025% |
| 1e-6, SCIP's default (now) | 110 | 0.0016% |

One of the failures also occurred without the new rows. The search for plans uses
linear rows only and was not affected: 111 runs with targets below a known income
gave no bound that was too low. SCIP's bound for the coupled equations remains
a floating-point result, not a proof.

### Rounding before improving

After 20 of 45 seconds the search found nothing better on weeks of Tokke–Vinje, and
on two cores the April 2020 week earned 10% less than on four. A log of the dispatch
threads showed why. The thread took the first linear program, which still lacks most
friction and turbine cuts, and improved its plan for 28 seconds. The program saw a gain,
but the plan's schedule earned 77,649 instead of 84,643, and 66,525 in another run.
Meanwhile later and closer programs waited. Rounding these takes about 4 seconds with the
dispatch, and gave 93,496 and 94,001.

Three changes (`dispatcher.rs`, `completion.rs`):

- Every solution of the linear program is rounded and valued, not only until a first schedule exists.
- Threads round before they complete and complete before they improve, the latest program first.
- Improvement proceeds in single steps. Each is dispatched, and kept only if the schedule earns more.

`check_gap` without a known schedule, old → new, with 45 seconds for a week and 60 for two:

| Tokke–Vinje case | Income, 2 cores | Gap, 2 cores | Income, 4 cores | Gap, 4 cores |
| --- | ---: | ---: | ---: | ---: |
| 15 April 2020, 7 days | +11.1% | 13.7% → 2.3% | +0.5% | 2.3% → 1.9% |
| 15 March 2024, 7 days | +2.9% | 8.7% → 5.7% | equal | 5.5% |
| 15 April 2021, 7 days | +4.0% | 5.5% → 1.4% | equal | 1.4% |
| 10 October 2022, 7 days | +0.22% | 0.46% → 0.24% | equal | 0.24% |
| 5 June 2023, 7 days | +0.23% | 0.27% → 0.04% | equal | 0.04% |
| 15 April 2020, 14 days | +2.8% | 3.4% → 0.6% | +2.8% | 3.4% → 0.6% |
| 1 September 2024, 14 days | −0.02% | 0.48% → 0.50% | +0.02% | 0.41% → 0.40% |

- Synthetic weeks on two cores, 15–20 seconds: `small-forebay-distributed` +1.4%, but its first
  schedule takes 5 instead of 3 seconds. `adjustable-gates` −0.05% and
  `distributed` −0.03%; the others, and all single days, within 0.03%.
- Without improvement `small-forebay-distributed` earned 2.4% less in both of two runs, and one day in June 2023
  0.02% less. It is worth keeping, but last.
- Completing a plan without excluding those dispatched since its program arrived made no consistent difference.
- March 2024 finds a plan worth 1.2% more only when completing the third program, which takes
  40 seconds.

## Robustness

**Settings.** Each of nine internal constants of the dispatch was multiplied
and divided by four on three saved seven-day plans of Tokke–Vinje, with 25
seconds each. All 54 runs gave a verified schedule, and income changed by
−0.037% to +0.039%.

**Input.** Twenty Tokke–Vinje cases, the original data and four variants with
prices and inflows shifted by about 1%, gave a schedule for 36 of 37 plans
over seven days and 29 of 31 over fourteen. The others ran out of time. Income
was within 1.0% of each case's upper bound over seven days and 1.1% over
fourteen.

**Start.** The same plans were dispatched from other flows, with every running
unit at its lowest, middle or highest. Income differed by at most 0.06% from
the planner's own start, except one run that found its first schedule after
28.6 of 30 seconds and lost 0.46%. With 60 seconds it lost 0.01%.

**Upper bound.** In 132 random cases with two or three units and two or three
hours, every on/off plan was also dispatched on its own. All gave a schedule and
no plan earned more than the bound. Within two seconds one case missed the best
plan by 2.5%.

**Infeasible after a start.** The seven-day synthetic case
`small-forebay-distributed` loses its first generating unit for the second half
of the week. SCIP proves it infeasible in 0.16 s, but from the earlier schedule
the search reported no proof after 6 s. It waited for the dispatch of the start,
and then took the empty clock as a sign that nothing was proven. It now reports
the proof, still after 6 s.

The dispatch spends that time restoring limits that it cannot restore. Its first
trajectory empties the forebay and exceeds the limits by 10⁷ times their range, of
which each step of the SQP removes some 0.15%. Ending a solve that would need more
than 30 or 100 further steps at its present rate did not help, since the next solve
goes on with more operating points.

Two attempts to stop dispatch at the proof lost valid schedules and were dropped:

- **Always.** The proof holds on the time steps of the case only. Of 60 random cases
  with an open tunnel from a small pond, 12 had a proof, and dispatch of a start
  found a schedule for 10 of these on finer steps.
- **Only if no flow follows the water levels.** SCIP keeps limits to 1e-9 and
  verification accepts 1e-7. A lake with one unit and prescribed decisions, whose
  limit on storage is rounded by 0.01 m³, has a proof and a verified schedule.

## Time

The first verified schedule of Tokke–Vinje takes about 12 seconds over seven
days and 28 over fourteen (around 6 seconds for the first linear program, 5 for
the completion linear program, and 17 for the first dispatch on 1 September
2024). Over fourteen days one iteration costs twice as much, and half as many
again are needed. Sixty seconds are barely enough there.

On the fourteen-day `small-forebay-distributed` stress case, completing a
fractional solution into whole on/off decisions took about 21 seconds. Thousands
of learned exclusions (2,000–4,100 on/off rules of 30–60 decisions each) were
stored alongside the physical linear equations, so every decision re-checked
every learned exclusion touching that unit and every restart passed all of them
into the linear program solver. Range tightening also rippled small continuous
bound changes across all 336 hours for up to 20 visits per row. Keeping learned
exclusions separate—checked only when one of two watched decisions is broken,
leaving only infeasibility cuts from failed solves in the linear program—reusing
the propagation queue, and stopping small continuous ripples earlier (at 4
visits and 5% minimum bound gain) gave the following alternating `schedule` runs
on four cores (income is the mean across rounds):

| Case | Allowance (s) | First schedule before → after (s) | Return time before → after (s) | Income before → after |
| --- | ---: | ---: | ---: | ---: |
| `small-forebay-distributed`, 14 days (3 rounds) | 30 | 20.80–21.24 → 12.11–13.40 | 30.11–30.25 → 30.11–30.15 | 797,583 → 793,038 |
| `small-forebay-distributed`, 7 days (2 rounds) | 15 | 3.15–3.33 → 2.20–2.29 | 12.18–12.67 → 9.70–9.73 | 452,747 → 449,728 |
| `distributed`, 14 days (2 rounds) | 15 | 2.20–2.28 → 2.00–2.14 | 15.10 → 15.10–15.11 | 1,012,848 → 1,012,738 |
| Tokke–Vinje, 1 September 2024, 7 days (2 rounds) | 35 | 13.40–13.64 → 11.53–11.63 | 35.25–35.33 → 35.16–35.28 | 5,774,791 → 5,775,074 |
| Tokke–Vinje, 1 September 2024, 14 days (2 rounds) | 60 | 27.93–28.16 → 27.45–29.25 | 60.37–60.40 → 60.45 | 12,683,669 → 12,679,232 |

Fourteen-day Tokke–Vinje is unchanged within run-to-run spread, because its
first-schedule time is dominated by the two linear programs and the first
nonlinear dispatch rather than on/off completion.

On a seven-day `schedule` run with a 15-second allowance, the `mixed-valley`
synthetic case (pressure tunnels, flow-dependent river travel time, and varying
inflows) finds its first verified schedule in 0.76 s and returns in 5.37 s
(income 658,739).

Profiling the first verified schedule on fourteen days of Tokke–Vinje (1
September 2024) showed that building the nonlinear dispatch model takes about
0.4 s per dispatch (under 3% of the total time), derivative evaluation about
0.3 s, quadratic program setup about 0.04–0.05 s per solve (~8% of each solve),
and nearly all of the remaining time goes into solving the two large linear
programs (~6 s and ~5 s) and the sequence of dispatch quadratic programs
(~12–14 s).

Eliminating the multipliers of the sparse inequality rows inside the bound
linear programs shrinks the factored system from ~342,000 rows to ~100,000 on
fourteen-day Tokke–Vinje without changing equations or tolerances. Alternating
`schedule` runs on four cores (income is the mean across rounds):

| Case | Allowance (s) | First schedule before → after (s) | Return time before → after (s) | Income before → after |
| --- | ---: | ---: | ---: | ---: |
| Tokke–Vinje, 1 September 2024, 14 days (3 rounds) | 45 | 29.56–30.54 → 27.55–28.65 | 45.39–46.03 → 45.45–45.49 | 12,679,232 → 12,676,190 |
| Tokke–Vinje, 10 October 2022, 14 days (3 rounds) | 45 | 38.73–39.26 → 33.34–33.94 | 45.33–45.39 → 45.41–45.48 | 47,791,002 → 47,795,373 |
| Tokke–Vinje, 1 September 2024, 7 days (2 rounds) | 30 | 11.44–15.48 → 11.19–11.83 | 30.20–30.35 → 30.34 | 5,774,197 → 5,774,999 |
| `distributed`, 14 days (2 rounds) | 15 | 2.13–2.16 → 2.02–2.31 | 15.11–15.13 → 15.17–15.22 | 1,012,723 → 1,012,728 |

Two further changes cut first-schedule time on fourteen-day Tokke–Vinje:
warm-starting the dispatch quadratic program solver from the previous
active-limit pass when newly crossed rows are at most 5% of the active rows, and
dispatching a conflict-free rounded on/off plan directly before running the
completion linear program while no verified schedule exists yet. Alternating
`schedule` runs on four cores (income is the mean across rounds):

| Case | Allowance (s) | First schedule before → after (s) | Return time before → after (s) | Income before → after |
| --- | ---: | ---: | ---: | ---: |
| Tokke–Vinje, 1 September 2024, 14 days (3 rounds) | 45 | 28.02–28.47 → 23.29–23.94 | 45.45–45.48 → 45.49–50.13 | 12,676,190 → 12,679,011 |
| Tokke–Vinje, 10 October 2022, 14 days (3 rounds) | 45 | 32.30–34.49 → 31.42–32.24 | 45.30–45.45 → 45.38–45.53 | 47,795,373 → 47,789,628 |
| Tokke–Vinje, 1 September 2024, 7 days (2 rounds) | 30 | 11.54–12.33 → 10.97–11.28 | 30.19–30.24 → 30.44–30.95 | 5,775,022 → 5,774,243 |
| `small-forebay-distributed`, 14 days (2 rounds) | 30 | 10.97–11.60 → 11.15–11.38 | 30.11–30.12 → 30.10–30.11 | 789,764 → 789,764 |
| `distributed`, 14 days (2 rounds) | 15 | 2.18–2.27 → 2.54–2.62 | 15.14–15.28 → 15.15–15.16 | 1,012,353 → 1,013,047 |

On 1 September 2024, one of the three rounds started a final dispatch step just
before the 45-second allowance and returned at 50.1 s (the other two returned at
45.5 s). On `distributed`, dispatching the directly rounded plan before the
completion linear program delayed the first verified schedule by 0.35 s but
raised final income by 694.

Upgrading `piqp` to `c734fdc` (unified block factorization with `faer`,
conjugate-residual linear refinement, leaf elimination before minimum-degree
ordering, and deadline checks during setup and long factorizations) gave the
following alternating `schedule` runs on four cores (income is the mean across
rounds):

| Case | Allowance (s) | First schedule before → after (s) | Return time before → after (s) | Income before → after |
| --- | ---: | ---: | ---: | ---: |
| Tokke–Vinje, 1 September 2024, 14 days (3 rounds) | 45 | 23.65–26.11 → 21.98–23.10 | 45.47–50.09 → 45.44–45.55 | 12,679,011 → 12,682,199 |
| Tokke–Vinje, 10 October 2022, 14 days (3 rounds) | 45 | 31.32–33.39 → 23.05–25.70 | 45.46–45.51 → 45.37–45.41 | 47,789,628 → 47,791,866 |
| Tokke–Vinje, 1 September 2024, 7 days (2 rounds) | 30 | 11.58–11.63 → 7.23–7.40 | 30.24–30.32 → 30.20–30.21 | 5,774,243 → 5,774,572 |
| `small-forebay-distributed`, 14 days (2 rounds) | 30 | 11.04–11.40 → 11.15–11.16 | 30.11–30.12 → 30.11–30.12 | 789,764 → 789,763 |
| `distributed`, 14 days (2 rounds) | 15 | 2.70–2.71 → 2.62–2.65 | 15.16–15.18 → 15.15–15.16 | 1,013,093 → 1,012,980 |

Upgrading `piqp` further to `50095ae` (pivot shifts, recovery from a standstill
and a faster setup) gave the following alternating `schedule` runs on four cores,
with three rounds and an allowance of 45 s (income is the mean across rounds):

| Case | First schedule before → after (s) | Return time before → after (s) | Income before → after |
| --- | ---: | ---: | ---: |
| Tokke–Vinje, 2 September 2024, 14 days | 22.96–25.28 → 21.11–23.05 | 46.34–46.51 → 46.39–46.56 | 12,689,874 → 12,692,071 |
| Tokke–Vinje, 3 October 2022, 14 days | 21.44–24.46 → 21.92–23.08 | 46.30–46.34 → 46.29–46.52 | 63,328,696 → 63,335,881 |

Only the income of the 2024 case changed by more than the spread between rounds.

Five exact tightenings narrowed reservoir level and tunnel flow ranges in the
linear relaxation: four without adding linear program rows (propagating
junction water-balance bounds onto incident tunnels, using head-reachable
tunnel branch ranges in the energy envelopes, bounding total storage over
directly tunnel-connected lakes so internal tunnels cancel when narrowing
level ranges from row prices, and solving the passive-tunnel step bound by
bisection and best-first halving instead of coarse uniform volume slices),
plus running at most one extra rough cut round before narrowing when time
allows (within a fifth of the remaining allowance). On Tokke–Vinje March 2024,
this shrank Våmarvatn's reachable level range from 677.0–687.8 m down to
677.0–682.1 m (plan-fixed) and 677.0–682.9 m (case-wide). Paired
`objective_bound` runs on identical saved schedules:

| Case | Allowance (s) | Scope | Upper bound before → after | Gap before → after |
| --- | ---: | --- | ---: | ---: |
| Tokke–Vinje, 15 March 2024, 7 days | 15 | Case | 1,761,598 → 1,753,406 | 9.68% → 9.17% |
| Tokke–Vinje, 15 March 2024, 7 days | 45 | Case | 1,761,424 → 1,744,428 | 9.67% → 8.61% |
| Tokke–Vinje, 15 March 2024, 7 days | 45 | Plan | 1,684,589 → 1,660,466 | 4.88% → 3.38% |
| Tokke–Vinje, 15 April 2020, 7 days | 45 | Case | 98,176 → 97,729 | 17.37% → 16.84% |
| Tokke–Vinje, 15 April 2020, 7 days | 45 | Plan | 86,534 → 84,765 | 3.46% → 1.34% |
| Tokke–Vinje, 1 September 2024, 14 days | 45 | Case | 12,753,852 → 12,737,678 | 0.64% → 0.51% |
| `small-forebay`, 7 days | 15 | Case | 457,172 → 457,165 | 4.96% → 4.96% |
| `small-forebay`, 14 days | 15 | Case | 793,926 → 793,922 | 5.58% → 5.58% |

Using each unit's supply-tree root reservoir (from `supply_resistance`) and that
lake's own minimum head rather than the intake junction's lower head bound in the
intake energy ceiling (`energy.rs`) further lowered 15 s `small-forebay` bounds to
456,427 (4.79%, 7 days) and 792,957 (5.46%, 14 days), and nudged 45 s Tokke–Vinje
case bounds to 1,744,144 (8.59%, March 2024) and 12,737,457 (0.51%, 14-day
September 2024).

On two alternating cold `schedule` runs of fourteen-day Tokke–Vinje (1
September 2024, 45 s allowance; actual return time 45.0 s in all runs),
first-schedule time was unchanged within spread (19.41–20.24 s → 19.58–20.73 s)
and verified income rose from 12,683,576 to 12,687,059.

### Order of the equations at the operating instants

The instants at a storage vertex share one head. Its level law used to be written
by the first of them, and is now written after all instants. The problem is the
same, but its variables and rows have another order. That made no consistent
difference in time or income. Alternating both versions, old to new, over three
rounds each:

| Case | Limit (s) | First schedule (s) | Income |
|---|---:|---:|---:|
| Tokke–Vinje, 1 September 2024, 14 days | 45 | 20.20–22.77 → 20.59–22.81 | 12,681,067–12,684,408 → 12,683,275–12,688,331 |
| Tokke–Vinje, 10 October 2022, 14 days | 45 | 24.77–26.02 → 24.84–27.43 | 47,805,142–47,807,751 → 47,794,366–47,794,367 |
| Tokke–Vinje, 10 October 2022, 14 days, later | 45 | 28.45–33.60 → 28.80–31.21 | 47,786,589–47,788,173 → 47,784,242–47,788,277 |
| Tokke–Vinje, 1 September 2024, 7 days | 30 | 8.91–10.91 → 8.04–9.84 | 5,775,100–5,775,193 → 5,775,194 |
| Tokke–Vinje, 15 March 2024, 7 days | 30 | 12.08–12.50 → 12.16–13.11 | 1,600,481 → 1,600,614 |
| `distributed`, 7 days | 20 | 3.22–3.63 → 3.27–3.92 | 493,708–493,839 → 493,840 |
| `small-forebay-distributed`, 7 days | 20 | 2.01–2.81 → 1.92–2.63 | 451,809 → 451,809 |
| `mixed-valley`, 7 days | 20 | 0.56–0.63 → 0.55–0.58 | 658,801 → 658,801 |

Income in October depends on how many improvements finish in time. The machine was
slower in the later rounds, and both versions then earned the same.

The order can still decide whether a dispatch succeeds. The test
`a_measured_level_knot_cannot_hide_a_head_peak_between_control_edges` starts with
two reservoirs exactly on level knots. With the laws of the vertices written before
those of the instants, the solver stops there and finds no step, in all four
orders of the variables tried. With the laws written after them it succeeds in all
four. The laws therefore come last, but a start on a knot remains a weak spot of the
solver.

### Behaviour that no test noticed

Changing the code at random places showed behaviour whose removal passed every
test. Each was then switched off in turn. A week of `fixed`, `small-forebay` and
`mixed-valley` and a day of Tokke–Vinje were solved three times for 8 s each:

| Switched off | Income | Upper bound |
| --- | --- | --- |
| Counting the timing of water entering a river when time steps are divided | within 0.03% | within 0.0001% |
| Energy of water spilled from a lake, in the energy account | within 0.03% | within 0.0003% |
| Limit at zero on tunnel flow into a river, in Newton's method | within 0.03% | within 0.0003% |

Equal runs on Tokke–Vinje differ as much, some of them beside a running build. The
rules stay, because they state the physics and cost nothing. None can make a bound
invalid: leaving out spilled energy only loosens it. The time steps kept when a
problem advances by an hour did not matter either: with or without them the first
verified schedule came after 0.01–0.04 s, with the same income to 0.001%.

Three rules did matter and now have a test. Without the transport resolution of
the schedule, a restart placed 3,823 m³ of 43,285 m³ wrongly in time instead of 13 m³.
The others are the check of the grid of a schedule and the rule for where the power
of a pump rises with head.

**Outlets beside a station.** The range of heads at which a junction balances its
water was not computed if one of its tunnels discharged into a river. Such a tunnel
now takes water by its own law and never returns any. One lake feeds a hub with a
30 m³/s unit and an open outlet, over twelve hours, with a target gap of 1% and an
allowance of 8 s (two equal runs each):

| Loss factor of feeder, outlet | Before | After |
| --- | ---: | ---: |
| 0.02, 0.1 | 47% after 8 s | 0.4 s |
| 0.02, 0.4 | 1.7–2.4 s | 0.1 s |
| 0.01, 0.1 | 0.3–0.4 s | 0.1 s |
| 0.005, 0.2 | 0.1 s | under 0.1 s |

In 40 random cases of this kind no known schedule earned more than the new bound.
Tokke–Vinje and the synthetic cases have no such outlet.

A weakness remains. With a feeder loss of 0.06 the bound is still twice the income
after 5 s, also without a river. Over 24 hours the gap of the first case fell from
46% to 16% after 12 s, and stayed above 1% for 40 s. The schedules are good: a steady
hour worked out by hand agrees with them. Probably the linear program lets the outlet
pass less water than the head of the hub drives through it. Two attempts gave
nothing: friction and head planes for the outlet in the energy account, and treating
the outlet as no supplier when looking for the lake that feeds a unit.

### Prices of inflow, removed

A former version priced an extra cubic metre of inflow by reservoir and hour, from
the multipliers of the final dispatch. Nothing in scheduling used the prices, and
they were rarely available:

- They need a dispatch that is first-order optimal. After 2 s, 5 of 18 synthetic
  watercourses of 24 and 72 h had them. Tokke–Vinje had none, because the
  dispatch stalls far from first-order optimal where gates are nearly closed.
- A loss and a gain have different slopes where a limit binds at a knot of a level
  table, at a sill or as another reservoir changes its rate. One slope was wrong
  for 655 of 1,174 values in random cases. Both slopes took an extra search over sides.
- Each change to the equations of dispatch had to be repeated for the prices.

Two changes made more schedules priceable. Refining every new best plan during the
search changed income by at most 0.02% in either direction, but cost 0.4% on one
case with two processors. Solving for income again after replay adds steps or
instants raised 24 h of `small-forebay-distributed` by 0.03% and a Tokke–Vinje week
by up to 0.009%. Neither was kept.

To value water, solve again with more inflow and compare the incomes. A price for
one cubic metre is hard to get that way where slopes differ: on exact coincidences,
0.001 m³/s of extra inflow matched 359 of 520 reference values and 0.1 m³/s 47 of 200.

If local pricing is revisited, including all limits at their actual distances and
all turbine-efficiency and spillway-crest kinks within unit reach in one linear
program bounds the remaining reachable income directly and solves the nearly-closed
gate problem: on seven-day Tokke–Vinje (15 March 2024, income 1,606,178), reachable
income dropped to 32.38 and prices were published in 1.0 s; on 15 April 2020
(income 83,644), an unrefined schedule had 39.54 of reachable income (withheld, as
refining earned 27.80) and a refined schedule dropped to 0.04, matching independent
`±1`, `±10` and `±100` m³ perturbed solves to six decimal places on Bandak,
Vinjevatn, Byrtevatn and Venemo.

## What did not help

| Idea | Result |
| --- | --- |
| Per-step McCormick bounds on stored-energy release `(E[t] − E[t+1]) / T` from convexity of `Ψ` | Shaved only 10 (0.002%) off 7-day `small-forebay` while adding ~11,400 rows to Tokke–Vinje, regressing 15 s March 2024 from 9.12% to 9.81% |
| Deactivate zero-dual energy and cut inequalities before `linear_scip` | Dropped up to 76,140 of 162,566 rows on Tokke–Vinje (sped up `small-forebay` SCIP by ~30%), but SCIP still did not finish the Tokke–Vinje root linear program within the remaining 5–8 s of a 45 s allowance |
| Reserve half of `objective_bound` time for SCIP MILP (`linear_scip`) | Regressed 15 s Tokke–Vinje gaps (16.96% → 25.78% in April 2020, 9.16% → 13.25% in March 2024) because SCIP did not finish its root linear program within 4 s |
| Start priced cut rounds (`Cuts::priced`) at `1e-3` instead of `1e-2` | Barely moved 45 s March 2024 (8.57% → 8.49%) and slightly regressed 15 s (9.16% → 9.27%) |
| Run three rough cut rounds before volume narrowing (up to a third of remaining time) | Lowered the 45 s March 2024 bound by another 0.1–0.2%, but starved the main cut loop on a 15 s allowance (gap jumped from 9.68% to 15.70%); capping at two rounds within a fifth of the allowance kept gains at both 15 s and 45 s |
| Reach the limits first, then raise income | First schedule after 4 instead of 24 seconds over fourteen days, with 12 to 17% less income. Two of three plans did not recover |
| Accept 1% instead of 0.1% error in the first solve | At most 3 seconds earlier, up to 0.05% less income |
| Keep the active limits of the previous step | No consistent difference |
| Keep all limits in every quadratic program | 7 to 9 seconds later over fourteen days |
| Widen the initial active-limit margin in dispatch quadratic programs (5% or 10% of step reach) | 1 to 3 seconds slower over fourteen days on two Tokke–Vinje weeks; fewer retries did not offset larger factorizations |
| Warm-start every active-limit pass in dispatch quadratic programs unconditionally | Saved 4.4 s on 1 September 2024, but slowed 10 October 2022 by 3.8 s when the first pass added thousands of newly crossed rows and stalled before restarting cold |
| Relax the inner quadratic program residual from $10^{-9}$ to $10^{-8}$ | Same iteration count (45–50 Newton steps) and no consistent speed-up |
| Eliminate inequality multipliers in dispatch quadratic programs too | Slower on 1 September 2024 than keeping full systems in dispatch, because reduced storage-chain inequalities are denser than bound envelopes |
| Eliminate both equality and inequality multipliers in bound linear programs | Up to 2 seconds earlier on 10 October 2022, but added a deterministic 4.5-second overrun on 1 September 2024 (49.4–49.8 s vs 45 s) from heavier uninterruptible setup |
| Remove intermediate allocations and re-sorting of sparse matrix entries in quadratic program reduction | Difference stayed within run-to-run spread on fourteen-day Tokke–Vinje, as reduction is a small share of dispatch time |
| Limit completion to one thread at a time before the first verified schedule | 0.6 s faster on 1 September 2024 and `small-forebay-distributed`, but 3.5 s slower on 10 October 2022 because a later, tighter linear program finished dispatch before the first one |
| Fewer initial rows for stored energy and unit power (−15%) | The first linear program takes as long as before |
| Choose on/off plans from the multipliers of a dispatch | Promised 1%, but lowered income in 13 of 14 trials. A price holds for small changes of flow only |
| Plan again with the laws near a verified schedule | 0.01 to 0.07% less income |
| Keep every processor busy with new plans near the latest linear program | Up to 11% less income in the April 2020 week and 5% or more in two days of March 2024. The processors also solve these programs, and more plans leave less time for each |
| Remember the dispatched plans when the search starts again on finer steps | The best plan of a small watercourse in 11 instead of 10 of 14 runs, which is within the variation between runs |
| Bound over time how far a tunnel can lift a lake above its supplier | The bound of the March 2024 week fell by 0.4%, those of four other cases by 0.07% at most. Most linear programs took up to twice as long |
| Narrow the volumes again with the prices of the final linear program, as if the best income were known from the start | The bound of the March 2024 week fell by 0.4%, and by 0.03% more the next time. `objective_bound` now does this while it gains, see above |
| Limit the volumes of key lakes with linear programs of their own, `min ± V` with income at least that of the known schedule | On the March 2024 week Førsvatn's greatest volume fell from 0.38 to 0.29 of its range, but least volumes did not move. The bound after 100 seconds was 1,724,272 against 1,724,045 without, since 14 programs took 26 seconds. Stopping them after 15 iterations gave useless limits, as did an accuracy of 1e-2 without scaling the objective |
| Tighten flow ranges by [auxiliary optimizations](https://doi.org/10.1007/s10898-016-0450-4) | 60 seconds without narrowing the main tunnel |

One known weakness remains. A dispatch can end where every small change raises
the violation, although a schedule exists elsewhere, for example for a lake whose
level falls 50 m over 18,000 m³ within an hour, where only the lowest flows obey
the power limit.
