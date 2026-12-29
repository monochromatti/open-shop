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

### Inflow values where two events meet

Random cases with a power limit that binds where a reservoir crosses a level knot
or a sill, at or near a change in the filling rate or a knot of another reservoir.
Loss, gain and price are compared with replays after steps of 10⁻⁷ to 10⁻² m³/s.

| Events | Values | One slope | Both, one confirming solve | Best over both sides |
|---|---:|---:|---:|---:|
| At the same time, 10 kinds | 1,174 | 655 wrong | 442 refused | all right |
| 10⁻⁶ to 10⁻³ h apart | 360 | not measured | 35 wrong | 12 refused |

Of the 348 values returned for events apart, 338 lie within what those steps give.
The other ten follow the larger step to within a few per cent.
Two things mattered. Confirming the relaxed direction by one more solve is not
enough: the relaxation often lets a side fall for free, and the actual best
direction has other sides. And a fixed time for calling events simultaneous fails,
since it must match the slack within which a limit counts as binding.

Most solves return no prices at all, with or without this, because their dispatch
is not first-order optimal. The next section says why.

Dispatching again with a little more or less water is no simple replacement. On
the exact coincidences it matched 359 of 520 reference values with 0.001 m³/s of
extra inflow and 47 of 200 with 0.1 m³/s.

### Why most schedules had no prices

Eighteen synthetic watercourses of 24 and 72 h, solved for 2 s. Seven closed the
income gap early and were dispatched once more to the first-order conditions. Their
residuals were at most 7·10⁻⁸ and five had prices. Ten ran out of time without that
step, and none had prices. One found no schedule. A longer limit did not help,
since the search used all of it. Five things stood in the way:

1. **No time for the last refinement.** It only got what the search left. A plan
   that is the best so far is now refined at once on the thread that found it.
2. **It stopped after a change of steps or instants.** The income solve gained, the
   finer replay found an exceeded limit, and the repair cost more than the gain. The
   starting schedule was returned without another solve that knew the limit. This
   raised income over 24 h of `small-forebay-distributed` by 0.03%.
3. **Pricing did not know limits that bind within a step.** Dispatch adds the
   instants at which a reservoir with dispersed arrivals is fullest or emptiest,
   but the schedule does not record them. With them, nine small cases that dispatch
   had solved to optimality went from residuals of 0.1 to 0.3 to 10⁻¹¹.
4. **The test was stricter than the prices need.** Mixing the controls of nearby
   optima gave 177 schedules with residuals between 10⁻⁸ and 10⁻⁵. Their prices
   differed from those at the optimum by at most 4·10⁻⁷ of the largest price, and
   by 4·10⁻⁸ below 10⁻⁶. Above 10⁻⁵, some were off by 14%.
   The limit is now 10⁻⁶, but stays 10⁻⁸ where a loss and a gain can differ. There
   a residual below 10⁻⁶ hid differences of 4% between the two.
5. **`directions` failed at the least residual**, for eight of ten schedules with
   prices. A direction without limit gains any amount from it. Pricing now takes the
   residual out of the derivatives of income.

| 5 s, four processors | Before | After |
|---|---:|---:|
| Synthetic cases with prices, of 18 | 5 | 12 |
| `small-forebay-distributed`, 24 h, residual | 8.7 | 7·10⁻⁴ |

Runs that alternate both versions, median income after against before:

| Case | Limit, s | Runs | Difference |
|---|---:|---:|---:|
| Tokke–Vinje, 168 h | 45 | 3 | +0.0003% |
| `small-forebay-distributed`, 72 h | 10 | 4 | +0.02% |
| `distributed`, 72 h | 10 | 4 | −0.01% |
| `small-forebay-distributed`, 72 h, two processors | 6 | 3 | −0.4% |
| Three other 72 h cases, two processors | 6 | 3 | 0 to +0.002% |

With two processors, refining a plan keeps the only dispatch thread from others.
The first schedule comes as early as before.

Reserving a fixed share of the time for the refinement was worse. It takes time
from a search that has found no schedule yet, and `fixed` over 72 h lost 0.2% at a
limit of 2.5 s.

`distributed`, `fixed` and `small-forebay-distributed` over 72 h and Tokke–Vinje
still end far from first-order optimal. On Tokke–Vinje the residual is about 2,000,
and the steps of dispatch shrink to 10⁻⁴ of the ranges, for a reason not yet found.

### Dispatch and pricing must state the same problem

Dispatch solves the problem of a schedule and pricing differentiates it, but each
wrote it down for itself. A limit that only one of them knew stayed unnoticed. Yet
it shows: dispatch reports an optimum, and pricing finds a direction with more
income. `an_optimal_dispatch_is_stationary_for_pricing` now compares the two for
varied small cascades. Such cascades revealed three disagreements:

1. **Several peaks in one step.** The common list of instants had only the highest
   and lowest volume of a hydraulic step. A forebay can be full twice in one step,
   and pricing then missed one of the limits. It found residuals up to 0.03 for 3 of
   515 optimal dispatches. The list now has every time at which the volume turns.
   Replay, dispatch and pricing all take their instants from it.
2. **Two scales for one limit.** Replay accepted an excess of 6·10⁻⁸ of a reservoir.
   Pricing related it to the volume of an interval, found 1.1·10⁻⁷ and returned an
   error, for 9 of 240 cascades. Now only replay judges limits, and pricing checks
   that storage and heads follow from the controls.
3. **Limits just out of reach.** Dispatch can stop 10⁻⁵ of a range short of a limit
   where almost no income is at stake. Pricing only knew limits within 10⁻⁸. If those
   do not explain a dispatch, it now tries the limits within 10⁻⁴, and keeps those
   whose multiplier exceeds their slack. Trying them at once failed where two events
   nearly coincide, since the limit then seems to bind at both.

Of 240 random cascades, 215 now have prices instead of 200. Dispatching again with
slightly more and less inflow gives the same prices, up to the noise of the
differences.

The remaining residuals, up to 4·10⁻⁴ in a thousand cascades, are errors of the
dispatch. It holds a limit at the time of an earlier iterate's peak, 10⁻⁴ to 6·10⁻⁴ h
from the peak of the final one. Near a peak, an error in time changes the volume only
to second order, so replay accepts it. With the instants of dispatch the residual is
10⁻¹¹.

Limits moved inward because finer steps exceed them are a difference too, since
pricing uses the physical ones. They do not explain Tokke–Vinje: 39 power limits had
moved there, and pricing with them left the residual at 1,700.

## What did not help

| Idea | Result |
| --- | --- |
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
| Narrow the volumes again with the prices of the final linear program, as if the best income were known from the start | The bound of the March 2024 week fell by 0.4%, and by 0.03% more the next time |
| Tighten flow ranges by [auxiliary optimizations](https://doi.org/10.1007/s10898-016-0450-4) | 60 seconds without narrowing the main tunnel |

One known weakness remains. A dispatch can end where every small change raises
the violation, although a schedule exists elsewhere, for example for a lake whose
level falls 50 m over 18,000 m³ within an hour, where only the lowest flows obey
the power limit.
