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

### Why Tokke–Vinje kept a wide gap

Mostly because the schedules were poor, and less because the bound was loose. With the
on/off plan kept, the bound of the best known schedules is within 2.0% in March 2024 and
0.43% in April 2020. SCIP does not finish its root program on these weeks, so the plans come
from the linear programs alone. Three changes helped, in this order. `check_gap` without a
known schedule, seven days, 60 s:

| | 15 March 2024 | 15 April 2020 | 1 September 2024 |
| --- | ---: | ---: | ---: |
| Before | 1,603,617, gap 10.6% | 83,956, gap 17.0% | 5,775,048, gap 0.39% |
| Least flows met by whole units (`minimums.rs`) | 1,658,817, gap 6.2% | 93,992, gap 2.8% | 5,774,898, gap 0.38% |
| Friction by the number of running units (`cuts.rs`) | 1,657,886, gap 6.0% | 93,996, gap 2.4% | 5,776,672, gap 0.32% |
| Restart on narrowed volumes, one station at a time (`dispatcher.rs`) | 1,673,399, gap 3.3% | 95,029, gap 0.91% | 5,776,884, gap 0.28% |

The first three rows also had the planes of the next section. The last row gives the median of
ten runs in March, which ranged from 3.2% to 3.8% depending on which thread finished first. Two
runs before had given 2.8%, so trust no pair of runs here.

**Least flows.** A river below a plant needs a least flow. The linear program ran a unit for a
fraction of every hour to supply it, where a real plan runs or opens a bypass. SCIP finds
the same rows only if its presolve may replace columns by sums of others, which the
search forbids so that it can read the ranges of volumes.

**Friction.** The tangents charged friction for the mean flow of a step, so four units at a
quarter looked cheaper than one. Leaving the new rows out of the final version widens the gap by
0.4 points in March, 0.3 in April and 0.07 in September. The tunnels below the merged intakes
of Songavatn and Bitdalsvatn receive water from two lakes and are not covered.

**One station at a time.** After its first schedule, the search asked for up to 296 switches at once,
needed 17 to 40 s to repair them and gained nothing. Holding every plant but one at the best
schedule works: Kjela alone gave 8,900 in March, then Vinje 11,200. It needs volumes narrowed by a
schedule, since Kjela otherwise runs at 0.7 throughout and rounding changes nothing. A search
therefore starts again from its first schedule.

Over fourteen days with 120 s, April went from 5.3% to 0.3%. March stayed at 7%. Its first schedule
takes 31 to 42 s and a dispatch 20 to 40 s, so few stations have a turn and none helped. In three of
nine runs the narrowed program was solved in time, which gave 5.2 to 5.3%.

In 18 synthetic cases the tree search works and little changes. `small-forebay` over seven days
gains most, 4.26% → 3.89%. `adjustable-gates` loses 0.02% of income over a day and 0.11 to
0.19% over a week, in each of three repetitions.

**Narrowing again.** `objective_bound` repeats the narrowing of the volumes with the final prices
while the bound falls. With the plan kept, March went from 2.76% to 2.34% (60 s, same schedule).
We had given this up when the schedule was poor.

**What remains** with the plan kept lies for about half in the levels of Våmarvatn and
Førsvatn. Confining these to 1 m around the schedule, which is no valid bound, takes March from
2.76% to 1.34%. The relaxation itself allows them several metres late in the week,
so better estimates of their ranges cannot help there.

**A spill that verification missed.** A lake that starts half a metre above a spillway crest
fell below it within minutes. The step and the half steps of the replay both evaluate the
spillway at the mean level, which was below the crest, and saw no spill. The better search
exploited this. The replay now also compares the spill along the step.

### Planes between two lakes, removed

Two additions tied an open tunnel between two lakes more closely to the levels: planes below the loss
`Q (H_a − H_b)` in the flow and both levels, and planes above the flow in the volumes with the
curve of each lake instead of lines around it. They took 1,060 lines (936e3b6 and
2d1871f). Taking them out again, two alternating rounds:

| | With both | Without the volume planes | With neither |
| --- | ---: | ---: | ---: |
| 15 March 2024, `check_gap` 60 s | 3.21%, 3.23% | 3.14%, 2.86% | 3.18%, 3.23% |
| 15 April 2020, `check_gap` 60 s | 0.91%, 0.91% | 0.90%, 0.91% | 0.91%, 0.91% |
| 1 September 2024, `check_gap` 60 s | 0.27%, 0.32% | 0.27%, 0.29% | 0.28%, 0.30% |
| 15 March 2024, `objective_bound` 60 s | 2.59% | 2.69% | 2.72% |
| The same with the plan kept | 1.88% | 1.98% | 2.01% |
| `joined-lakes`, 7 days, `check_gap` 15 s | 0.007% after 2 s | 0.007% after 2 s | 0.104% |

They looked better when the schedules were poor: +4% income in April, now nothing. They
are worth another look if a tunnel between lakes dominates a case.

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

## Planning one day with water values from several forecasts

A script, since replaced by `python/examples/day_by_day.py`, solved days 2 to 7 from eight storages for six made-up
forecasts, averaged the income, and planned the first day alone with the resulting
cuts. The watercourse has a lake of five days at full turbine flow above a pond that
fills or empties within a day, and nearly spills at the start. Each first day is then followed by the rest of
the week for twelve other forecasts, which are fully known from the second day.
Income is relative to planning the whole week on the mean forecast. The gap is what
better schedules for the rest of the week could add at most, on average.

| Plan of the first day | Solve (s) | Prices uncertain: income | Gap | Floods too: income | Gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Whole week, mean forecast | 1.5–1.7 | 368,095 | 186 | 374,845 | 119 |
| One day, constant water values | 0.1 | −765 | 632 | −1,215 | 669 |
| One day, cuts of the mean forecast | 0.1 | −92 | 133 | +35 | 118 |
| One day, cuts of several forecasts | 0.1 | −336 | 501 | +34 | 120 |
| Perfect foresight | | +125 | 166 | +631 | 151 |

- One day with cuts is as good as the whole week within the solver gap, and solves
  more than ten times faster. Constant water values lose 0.2 to 0.3%, part of which
  is solver gap.
- Several forecasts gave no measurable gain over the mean forecast here, unlike with
  the slower pond [below](#a-seasonal-lake-and-forecasts-revealed-day-by-day). Perfect foresight
  earns at most 0.2% more here, so there is little to gain. The six forecasts are few.
- The cuts missed the income at three other storages by 8 to 20, and by 140 (0.04%)
  near the crest, where they are too low between samples.
- Paired differences over forecasts hide the error of the solver. In one run the plan
  with cuts of several forecasts seemed to lose 387 ± 62 with floods, and in the next it
  gained 34. The plans hardly differed. At a gap of 0.04% the upper bounds of the two
  were within 10 of each other. Compare such plans by their bounds too.
- The cuts take one to two minutes for 56 solves on four cores. The number of planes to
  try grows quickly with the number of reservoirs, so this suits two or three.

### A seasonal lake and forecasts revealed day by day

The trial above has no seasonal storage, and reveals the whole week on the second day.
A second one has a lake of 400 million m³ (185
days at full flow) with a fixed water value. Each morning shows the price level of the
day (32, 48 or 64) and whether a flood of two days has begun, with a chance of 12% a day.
Each day is planned alone with cuts for the pond in the state of that morning, on 100
paths of eight days. The cuts look five days ahead in steps of one day, from six pond
volumes. Every method is tried on the same paths.

| Cuts | Pond of 2.2 days | Pond of 0.6 days |
| --- | ---: | ---: |
| Mean forecast, income | 404,475 | 373,009 |
| Eight forecasts, each fully known from the second day | +3,359 ± 571 | −287 ± 214 |
| Average over tomorrow's states, day by day | +3,692 ± 518 | +196 ± 154 |

Errors are one standard error. The solver gap was 11 to 12 a day on average, so about
90 over a path. The simulated paths had a flood in 71 of 100, but its probability is
59%, so paths with and without a flood are weighted by their probabilities. Without
weights the gains look up to twice as large or change sign.

- These gains depend on the value of the water left after the eight days, 0.0105 per
  m³ in the table. That is far above what a nearly full pond is worth when a flood may
  come, and it rewards the mean forecast for ending with one. Valued by a recursion
  over 14 days, which has nearly converged, the gain of day by day on 100 new paths is
  10,219 ± 310 with the slow pond instead of 2,795 ± 593, and 430 ± 153 with the fast
  one instead of 23 ± 158. This value favours the method that it comes from. On days 9
  to 20 of 40 longer paths, where the end matters little, the gain with the slow pond
  is 14,594 ± 2,135, or 2.6%.
- So uncertainty is worth 2 to 3% with the pond that takes days to lower, and about
  0.1% with the fast one. The comparison below repeats this with equal end values.
- Day by day and eight forecasts do not differ clearly with the slow pond. The eight
  were drawn once, and in one state none had a flood, so the comparison also measures
  that draw.
- The cuts have no sample above the crest and overvalue water there by up to 2,129.
  Between samples they undervalue it by up to 836. Place samples above the crest and
  near the bend.
- Averaging over tomorrow's states needs no sampled forecasts. With nine states and six
  volumes it took 20 to 30 seconds, against 190 to 310 for eight forecasts.
- One-day solves close to a few units in 0.15 s. Solves of two to four days often took
  4 to 8 s and left gaps of 20 to 120, so work backwards one day at a time.

The comparison was then repeated on 80 new paths of 20 days. "Common end" means that
the cuts look five days ahead from the same end value, taken from the 14-day recursion.
The other mean forecast looks 14 days ahead by itself. Samples now reach above the
crest, river water is valued like the pond, and there are 12 forecasts per state. The
last four rows assume half or twice the true flood probability and look 10 days ahead.

| Cuts | Pond of 2.2 days | Pond of 0.6 days |
| --- | ---: | ---: |
| Mean forecast, common end, income | 936,297 | 904,431 |
| Mean forecast, own 14 days | −17,303 ± 1,263 | −6 ± 17 |
| Day by day, common end | +3,087 ± 813 | +922 ± 504 |
| Twelve forecasts, common end | +2,485 ± 596 | +310 ± 279 |
| Day by day, half the probability | +1,034 ± 170 | −506 ± 133 |
| Day by day, twice the probability | +1,311 ± 1,017 | −276 ± 877 |
| Mean forecast, half the probability | −25,944 ± 1,709 | −1,274 ± 242 |
| Mean forecast, twice the probability | −647 ± 251 | +470 ± 704 |

- With the slow pond, day by day earns 20,390 ± 1,915 (2.2%) more than a mean forecast
  that looks 14 days ahead. A longer horizon does not help the mean forecast: it spreads
  the flood over all days, never spills, and values a full pond too highly.
- Most of this gain comes from an end value that knows about floods. With that end
  value, the mean forecast is only 0.3% behind.
- A mean forecast with twice the true probability recovers most of the gain too. A
  deliberately cautious mean forecast is therefore a strong and simple alternative, but
  the right amount of caution must be found by simulation.
- With the slow pond, day by day still earns about 2% more than the 14-day mean forecast
  when its flood probability is wrong by a factor of two. With the fast pond no gain is
  clear, at most 0.1%.
- Day by day and twelve forecasts differ by 602 ± 353 and 612 ± 303, too little to rank
  them. The twelve took 12 to 17 times as long to value.
- All methods are scored with the common end value for the water left after day 20,
  which favours the methods that use it.
- One path stopped because `continue_from` refused a schedule: "executed storage lies
  outside its bounds at restart". A solve accepts storage outside its limits by 1e-7 of
  the range, but a restart accepted only rounding errors. It now starts at the limit.

`python/examples/day_by_day.py` is a shorter version of the method, with the slow pond
and a mean forecast that looks equally far ahead.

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
| Seek the highest and lowest volume of Våmarvatn and Førsvatn by linear programs | With the plan kept, the bound of the March 2024 week fell from 2.76% to 2.57% with 84 programs of 2 to 3 s. Narrowing all lakes again gives 2.31% without any |
| Complete a station's plan under the laws near a simulation, or improve it further | It returned the old plan, or took 10 to 15 s without gain. Dispatch corrects the flows of a rounded plan anyway |
| Separate violated laws again within a station's turn | 0.5% less income in the March 2024 week and 0.1% less in April 2020, as each turn took longer |
| Tighten flow ranges by [auxiliary optimizations](https://doi.org/10.1007/s10898-016-0450-4) | 60 seconds without narrowing the main tunnel |

One known weakness remains. A dispatch can end where every small change raises
the violation, although a schedule exists elsewhere, for example for a lake whose
level falls 50 m over 18,000 m³ within an hour, where only the lowest flows obey
the power limit.
