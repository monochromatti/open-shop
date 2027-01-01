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

Results with the inputs that the repository now generates, before the changes
under “Closing the gap of single days”. The gap is that of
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

The gaps above are from before schedules that miss a limit on the time steps of the
case were left without one. Six of the twelve in an earlier version of these tables
did, and their gaps include the error of the time steps. Such a schedule now gets no
gap, as others that need finer steps can earn more than the bound.
With a pond of 2,000 m³ and an open tunnel, a gap of 0.1% was reported for 153
where 198 is possible. Of the 15 synthetic and Tokke–Vinje weeks this concerns
one: on 1 September 2024 Vinje gives 121 W too much on the steps of the case.

`with_steps_of` bounds such a schedule on its own steps. Wide gaps there are mostly
real: of 19 cases with small ponds, a second search on these steps, started from the
schedule, found a clearly better one in 11, mostly within 3 s. Income rose from 198
to 326 in one and from 340 to 799 in another. In 9 the new schedule needed still
finer steps. September 2024 did not change. The merged steps are many, 31 to 406
for a few hours. A search that always moved to them once left two fourteen-day cases
without an answer (#199), so a search that does this by itself needs a limit.

In the runs of these tables the time limit was overrun by up to 24 seconds, before
linear and quadratic programs received the deadline and stopped between Newton
steps. Income varies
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

### Bounding one time step as a whole

Idea: let the linear program see only what crosses between time steps and pressure networks (volumes, stored energy,
water, power, on/off states), and bound each network during one step as a whole. Heads, tunnels and turbines would then
need no rows of their own. To estimate the gain without building it, the multipliers of today's linear program add up the
rows of a network and step to one inequality `g·x ≤ β`. SCIP then maximized `g·x` under the full equations (`hydraulics.rs`),
and the bound falls by the sum of `β − max g·x`. Where noted, these inequalities were added to the program and the prices
found again until little changed. All gaps are before the tree, with the bound alone and a known schedule.

| Case | Gap today | With whole steps | The same, with volumes within 5% of the range around the schedule (no valid bound) |
| --- | ---: | ---: | ---: |
| `small-forebay`, 1 day | 0.61% | 0.54%, repeated | 0.09% |
| `small-forebay`, 7 days | 2.53% | 1.4–1.6%, repeated | 0.75%, one step in 7 |
| `adjustable-gates`, 1 day | 1.68% | 1.64%, repeated | 1.36%, one step in 2 |
| `adjustable-gates`, 7 days | 2.34% | about 2.0%, 8 steps only | 1.98%, 12 steps only |

For 15 March 2024, 7 days, SCIP proved nothing within 60 seconds for the network step that joins 11 units through shared
lakes, and one point that it found broke the inequality, so the export was not exact there. This case says nothing.

- Whole steps alone do not close the gap, and SCIP needs 0.5 to 20 seconds for each.
- On/off states are not the reason. With all states held as in the best schedule, the gaps of five synthetic cases fell by
  0.00 to 0.07 points. With all unit flows held as well, 85 to 100% of each gap remained: the program credits up to 2.3% more
  energy for the same water.
- The line above stored energy is not the reason either. What it adds is worth at most 7% of a gap.
- On `small-forebay` the reason is the range of volumes in every step. On `adjustable-gates` it is not, and the
  reason is unknown.
- Every step adds its own small error. Halving one range in the tree removes the share of a single step, so exact
  laws in the limit do not by themselves close a week in reasonable time. Something has to narrow all steps at once.

### What holds up the bound of two Tokke–Vinje weeks

The synthetic cases above do not speak for Tokke–Vinje. We took the best schedule of 120 seconds, the linear program of its
bound after 220 seconds, and held more and more of the program at the schedule: first the on/off states, then the flows
of units within 0.3 m³/s, then those of tunnels and releases to rivers as well. HiGHS solved these programs without adding
new planes. For April it stopped without confirming the optimum, but agrees with our bound within 0.01 points.

| Held at the schedule | 15 April 2020, 7 days | 15 March 2024, 7 days |
| --- | ---: | ---: |
| Nothing | 0.87% | 2.72% |
| On/off states | 0.41% | 2.36% |
| Unit flows too | 0.27% | 1.26% |
| All flows | 0.23% | 1.01% |

- In April half of the gap depends on the on/off states. In March it is a seventh, and the timing of water with the same
  states is the largest part. The test does not tell whether better schedules exist there or the program overstates them.
- With all flows held, the March program credits energy for 12,800 more than the schedule earns. Vinje has 9,500 and Kjela 2,900 of the
  15,400 by which plants exceed it; Songa and Lio fall short. Vinje and Kjela draw from networks of several lakes joined
  by tunnels. In April the surplus is small, and most of it is at Hogga.
- `objective_bound` with the scope `ScheduleUnitCommitment` returns bounds from 10¹¹ on these two weeks. The linear
  program has a solution with these states, as HiGHS confirms, so the bound is valid but useless: our interior-point solver does not
  converge. Scaling flows by the largest unit flow (169 m³/s) instead of the largest river capacity (11,844) did not help.

### No single law: wide lake volumes hold up the Tokke–Vinje weeks

With all flows held, we compared the energy of the networks of Vinje and Kjela in the March program with the schedule, term by term.
We expected the tunnels between the lakes to be at fault. Instead, products of flow and lake level were: water arriving
at Førsvatn and Venemo is credited at levels 3–4 m too high, and the level below the Vinje turbines is 0.8 m too
low. Correcting both by hand lowers that gap only from 1.01% to 0.78%, so they are not the main cause.

Next we drew the whole bound with lake volumes kept within a band around the schedule, as a share of the
range of each lake, and left all flows and on/off states free (50–75 seconds, one core). This is a test, not a bound, since better schedules may
lie outside the band.

| Lakes kept in the band | Band | 15 April 2020 | 15 March 2024 |
| --- | ---: | ---: | ---: |
| None | | 0.87% | 2.76% |
| All | ±5% | 0.25% | 1.40% |
| All | ±1% | 0.13% | 0.95% |
| Vinjevatn | ±5% | | 2.22% |
| Totak, Våmarvatn, Venemo | ±5% | | 2.19% |
| Bordalsvatn, Førsvatn | ±5% | | 2.51% |
| These six | ±5% | | 1.60% |
| The other eleven, less Vatjern | ±5% | | 2.57% |
| Venemo | ±5% | | 2.76% |

The bound already narrows volumes with the multipliers of the income. We asked HiGHS for the least and greatest volume in
the middle of the week (hour 84) at which the March program still earns more than the schedule. Each answer took 1–2 minutes.

| Lake | Range now | Reachable | Schedule |
| --- | --- | --- | ---: |
| Vinjevatn | 0–1 | 0–1 | 0.63 |
| Venemo | 0–1 | 0.01–0.39 | 0.06 |
| Totak | 0–0.24 | 0.06–0.19 | 0.13 |
| Førsvatn | 0–0.23 | 0–0.20 | 0.15 |
| Våmarvatn | 0–0.24 | 0–0.23 | 0.06 |
| Bordalsvatn | 0.006–0.026 | 0.006–0.026 | 0.02 |

Better multipliers would therefore help only at Totak and Venemo, and Venemo does not matter for the gap. The rest of the ranges must be divided, as
a tree does. These tests do not show how many divisions a week needs.

### Splitting a week into blocks of steps with priced volumes

If each cut between two blocks of steps puts a price on the volume of every lake, the blocks can be bounded apart, and the sum of their bounds
holds for the whole horizon at any prices (weak duality). We tested blocks that start at hour 72 of the two Tokke–Vinje
weeks. Rivers have no delay there. The prices are those of the linear program of the week, which agree
on both sides of the cut. Starting volumes were free within the ranges of that program. Initial on/off states were held at the
schedule, so these numbers are slightly too small for a valid bound.

The excess is the bound less what the schedule of the week earns in the same hours, with the water priced. Per hour, it can be
compared with the whole March week, whose excess is 272 per hour (2.72%).

| Steps in the block, March | Starting volumes | Seconds | Excess per hour |
| --- | --- | ---: | ---: |
| 6 | Free | 300 | 281 |
| 12 | Free | 300 | 222 |
| 24 | Free | 300 | 250 |
| 48 | Free | 50 | 277 |
| 96 of 15 minutes | Free | 70 | 273 |
| 12 | Free | 50 | 232 |
| 12 | Free but Vinjevatn | 50 | 227 |
| 12 | Free but Totak, Våmarvatn and Venemo | 50 | 166 |
| 12 | Free but these four, Førsvatn and Bordalsvatn | 50 | 127 |
| 12 | Fixed | 100 | 59 |
| 24 | Fixed | 100 | 123 |

- Blocks alone gain at most a fifth on the whole week, and six times the time lowers the excess by only 5–7%. The same 24
  steps of April had a gap of 0.40% with fixed and 1.85% with free starting volumes after 50 seconds, as shares of the income of the block.
- We expected free starting volumes to cost much, and they do: four times the excess for 12 steps. We also expected longer
  blocks to do better, which they did not in this time.
- Better schedules for the same prices explain little: the best found earn 22 per hour more than the schedule in
  blocks of 12 and 24 steps, and 91 in blocks of 6. That part cannot close at these prices.
- Totak, Våmarvatn and Venemo matter most among the starting volumes. Vinjevatn, our first choice to divide, hardly matters.
- Quarter-hour steps behave like hourly steps over the same hours.

With an end value that is linear in volume, the library values flows, not volumes. A free starting volume
must therefore be priced at the difference between the prices at the start and the end of the block.

### Laws that stayed open however far the tree divided

Most gaps of the long cases come from ranges that the tree has no time to divide. Small
cases show the other kind: every law that the bound knows is met and the gap stays. Cases
of four hours with one plant, and one feature each, were run for five seconds with a target
of 0.01 %. Predicted from the equations alone, and confirmed:

| Case | Before | After | Missing law |
| --- | --- | --- | --- |
| Loss in the outlet of the plant | 53.8 % | 0.01 %, 2.9 s | level behind the machines |
| Pump | 0.36 % | 0.01 %, 0.1 s | power from below |
| Pump with a loss in its outlet | 0.69 % | 0.01 %, 0.1 s | both |
| Pump into a junction | 0.71 % | 0.01 %, 0.2 s | head of water delivered to a junction |
| Least level at a junction | 0.99 % | 0.01 %, 0.1 s | head at the ends of a step, not only its mean |
| River delay that depends on flow | 0.92 % | 0.01 %, 6 s | arriving part of a release, mean level, energy of waves within a step |
| Fixed river delay, small curved lake | 0.021 % | 0.01 %, 0.6 s | mean level of a lake |
| Capacity reserves | 7.6 % | 0.079 %, 5 s | power at the activated discharges |
| Capacity reserves and a loss in the outlet | 43.5 % | 0.04 to 6 %, 5 s | the same with its own level behind the machines |
| Capacity reserves, level of the lake nearly constant | | 0.01 %, 0.5 s | |
| Pump at negative prices | 1.9 % | 0.01 %, 0.1 s | power from above |
| Pump of fixed speed | 2.2 % | 0.01 %, 0.2 s | discharge that belongs to the head |
| Turbine with a greatest discharge for each head | 8.8 % | 0.01 %, 0.1 s | the same, at the ends of a step |
| Greatest power of the units on a steep small lake | 0.21 % | 0.01 %, 0.5 s | limits at the ends of a step |
| The same, level of the lake nearly constant | 4.7 % | 0.01 %, 0.1 s | |
| Least level at a junction of tunnels from two lakes | 1.3 % | 0.01 %, 0.5 s | flows in the tunnels at the ends of a step |

- The level behind the machines is now a head of its own. The outlet links it to the
  receiving node by the law of a tunnel or passage.
- The mean level of a curved lake was compared with the level at its mean volume. The two
  differ while the volume moves, so the tree went on dividing for an error that was none.
  The law now follows the path of the volume, and its planes meet the mean over the path.
- Dispatch values each plan once. With a free crest drowned by the lake, it sometimes stopped
  at 378 where 383 was possible, and the gap stayed at 1.5 % in some runs only. The search now
  dispatches a plan again, from the flows of the tree, when the errors of all laws together
  cannot explain the gap. Thirty runs of five outlets then all reached 0.3 %.
- One law for every outlet, with planes around `N(Q, h)` from halved cells, was simpler but
  slower: the outlet loss ended at 1.3 % after 5 s instead of closing in 3.8 s. The limits on a
  cell err to first order in its width, and two dimensions need too many cells.
- Reserves only had limits on `P ± r` from the capacity of a unit. They now have a discharge
  of their own in each direction, with the power of a unit as its law. One side of that law
  is enough: lower each `q⁺` until its unit gives just `P + r`, which also lowers the level
  in the outlet for the others. What stays in the first case is no law of the bound: the
  errors of all laws add up to 0.7 and the gap is 2.5. Verification solves the response with
  the mean heads of its own steps, which are finer, and the lake falls by 0.8 m in an hour.
  With operating steps of 1, 1/2 and 1/4 h the schedule earns 3178.7, 3179.8 and 3180.4, and
  the bound stays between 3181.2 and 3181.6. With a nearly constant level the gap closes. A row
  for the heads at the ends of a step would be wrong, as no schedule has to meet it.
- The power of a pump was held from below only, on the thought that no one gains by taking
  more. At negative prices one does. An existing test showed it, which had accepted a gap of
  6 % for a pump on a small forebay. It now asks for 0.1 %.
- The limits on power, and on discharge at a head, hold at every moment of a schedule. The bound
  now has them at both ends of a step as well, in the same planes as the mean. Below two lakes the flows in the
  tunnels change during a step, so the head of a junction at its end does not follow from its
  mean. There the bound has separate tunnel flows for the moment, with the law of friction
  and the balance of each junction. The heads move no further than the lake that moves most,
  as they all rise with every level. The 55 random cases and the days took as long as before.
  Not covered are gates with a choice of positions between several lakes, passages that can
  run partly full, and pumps of fixed speed. There only the mean is limited.
- Water that arrives in waves meets another level at each moment. The bound added the largest
  possible error, which no division of a range made smaller, and we first thought that only
  shorter steps could help. But the energy of the waves follows from the volumes alone:
  `mean((arrival − I)(head − h)) = ΔV/T · (ΔΨ/ΔV − h)`. This is one product of two small
  quantities. Exact samples of the polynomials gave the same bound with more code.
- The product then stayed at 0.019 % for minutes. The tree had halved the head of a unit thousands of
  times, down to a millionth of a metre, because this cut off a trace of income each time, while the first halving
  of the discharge cut off nothing and the third much. Now a gain smaller than what
  the laws may err by does not count, and two halvings are compared, then three. Two more cases with reserves closed
  sooner, one in 4.7 s that had stayed at 0.018 % for 10 s. Taking the best gain per halving over any
  number of them closed the same cases, but `adjustable-gates` cases grew worse (1.37 % instead of 1.01 %
  in 25 s). Counting only the gain beyond that of the undivided node changed nothing.
- PIQP at `b0e167d` is as fast as before on these cases, within the spread between runs.
- Four more cases closed without a change: two lakes on one junction, a limit on the level of
  a lake, a least discharge of a turbine at its head, and a spillway. For the spillway the
  income of the schedule, on finer steps, lies 2.6 % above the bound, which is for the hourly
  steps of the case. With steps of 1/8 h both are equal.
- Computing planes took 80 % of the search with reserves, and solving the linear programs the
  rest. Every law was tried over the whole case first and then over the ranges of the node,
  where planes are no further away. With the node first, and the whole only if a plane there
  is violated, a search visits five times as many nodes in the same time.
- A first version held power from below with the least of `1/η` over the ranges. Its
  error shrinks in proportion to the width, and a case with negative prices that had closed
  in 1.9 s stayed at 0.14 %: the tree had to divide the ranges of many nodes near the
  optimum. Planes around the power polynomial leave an error that shrinks as the square of
  the width, and the case closes in 1.9 s again.
- Dividing the column of the law that errs by most income, instead of the one with the
  largest gain from a single halving, closed a case in 0.7 s that had stayed at 0.18 %.
  A law whose ranges are wide gains nothing from one halving and never had its turn.
- Of 55 random cases of eight steps, those left open after six seconds fell from 12 to 2.
  The days of `mixed-valley`, `small-forebay`, `adjustable-gates` and Tokke–Vinje take as
  long as before within the spread between runs.
- Larger real cases, each started from the same plan, two processors per run:

  | Tokke–Vinje from | Length | Time | Gap before | Gap after |
  | --- | --- | --- | --- | --- |
  | 2024, hour 72 | 24 h | 120 s | 1.35 % | 1.16 % |
  | 2024, hour 72 | 48 h | 120 s | 3.84 % | 3.89 % |
  | 15 March 2024 | 7 days | 120 s | 2.74 % | 2.72 % |
  | 15 April 2020 | 7 days | 120 s | 0.89 % | 0.89 % |

  The laws are exact in narrow ranges, and in long cases the tree has no time to make them
  narrow. Short runs mislead here: twelve hours ended at 0.26 % before and 0.43 % after in
  30 s, and at 0.29 % and 0.28 % in 120 s. In 30 s the tree visits fewer than 250 nodes, and
  the result depends on how the time limit is shared between the phases.
- A test of narrow ranges found that the planes of a passage moved away from its discharge
  as the ranges of its levels shrank. The slopes come from a sample over the range of the
  flow, and a node that divides a level leaves that range wide, so that hardly any sampled
  flow was possible at the levels. The node now takes the flows that its levels allow. The
  error goes to zero, but no case here changed by more than the spread between runs.
- Every law may err by an equal part of the allowed gap. Laws with small errors could leave
  their rest to the others, with the greatest `τ` for which `Σ min(error, τ)` is within the
  gap. The Tokke–Vinje day closed in 17 s instead of 20 s, but `adjustable-gates` stayed at
  1.5 % instead of 1.3 % in each of two runs, and the other cases did not change. Dropped.

### Closing the gap of single days

Every plan near the optimum used to be dispatched long before the time limit, after which
nothing lowered the bound: between 60 and 300 seconds the gaps of the 24-hour cases moved by
0.003 percentage points at most. Now the tree also divides the ranges of flows, heads and
volumes and draws the rows around each law again on them (`local.rs`). The root narrows
every range to what a better schedule can reach (`scip.rs`). Every solution of the linear
program is rounded at once, and only the last is completed (`dispatcher.rs`).

`check_gap` with a target gap of 0.01% and without a known schedule, both versions side by
side on two cores each: 60 seconds for a week of Tokke–Vinje, 30 for a synthetic week and 15
to 20 for a day. "Before" already has the changes under “Why Tokke–Vinje kept a wide gap”.

| Case | Income before | Income now | Gap before | Gap now |
| --- | ---: | ---: | ---: | ---: |
| 15 April 2020, 7 days | 84,745–89,503 | 95,030 | 7.1–12.8% | 0.91% |
| 15 March 2024, 7 days | 1,593,015 | 1,660,220–1,674,182 | 10.4% | 3.5–4.6% |
| 15 April 2021, 7 days | 1,595,524–1,595,755 | 1,701,865–1,702,356 | 7.9–8.0% | none (1.1–1.5% above) |
| `small-forebay`, 7 days | 435,544 | 435,551 | 3.9% | 2.1% |
| `adjustable-gates`, 7 days | 599,010 | 599,173 | 2.4% | 2.3% |
| `distributed`, 7 days | 492,795 | 493,776 | 1.1% | 0.66% |
| `small-forebay`, 1 day | 100,493 | 100,493 | 0.40% | 0.02% |
| `adjustable-gates`, 1 day | 85,922 | 85,922 | 0.83% | 0.74–0.90% |
| `mixed-valley`, 1 day | 106,925 | 106,925 | 0.044% | 0.010% after 7–8 s |
| 16 January 2023, 1 day | 427,696 | 427,450 | 0.97% | 1.11% |
| 11 July 2022, 1 day | 3,102,432 | 3,102,232 | 0.25% | 0.22% |
| 5 June 2023, 1 day | 3,798,546 | 3,797,742 | 0.14% | 0.11% |

On four cores the dry weeks earned less than 1% more than before. The days of
Tokke–Vinje earn 0.01–0.05% less than before, in one run each, for a reason that was not
examined.

The bound of a Tokke–Vinje week depends on whether one more linear program of 3–4 seconds ends
before half of the time, so it jumps between a few values: in four pairs of runs, March 2024 had 2.9, 2.9,
3.5 and 3.6% with the tree that had calibrated numbers (see below) and 3.5, 3.6, 3.6 and 4.6% with the present one,
neither of which began before the time was up.

**One description of each law.** Stored energy, lake levels, friction and flow times
head each used to be written twice: as rows over the whole case and as closer rows at a node.
A head was a pair of linear estimates, replaced at a node by lines around the level. Now every
head is a column, and one function draws the planes of a law on any ranges (`local.rs`). This
took 240 lines of code less.

**No calibrated numbers.** The tree first had eight: when a complete plan leaves it (its errors worth
less than 2.5 times its gap), the least error worth a division, the least gain of a row, the number of
rounds of rows, the share of time to narrow at the root and the least shrinkage there, and
floors for prices and flows in the ranking of laws. Each now follows from the requested gap or the
physics:

- All laws together may overstate income by a tenth of the gap, each by an equal part. This decides
  which laws get rows, which are divided and when a plan leaves the tree. Rounds of rows and of narrowing go on
  while they lower the bound by more than this.
- The node with the highest bound comes first. Every division then works on what limits the result, and
  no rule is needed for when a plan is worth it.
- The range to halve is the one after which the planes of the laws take the most income from the solution,
  computed by drawing them. If none takes any, it is the one whose laws err by the most income.
- An error in head is worth the flow that moves at it in the solution, and nothing without flow.
- Narrowing accepts what weak duality proves with the multipliers of the linear program, for rows exceeded
  as much as replay accepts, not a margin of a millionth of the range.
- Narrowing takes at most half of the time left, as the linear programs before the tree do. With
  two uses of the time and no knowledge of which gains more, an equal split leaves the better one at least half.

Side by side at 0.01% this changed gaps of a week by −0.49 to +0.002 points on the synthetic cases (`small-forebay`
2.57% → 2.08%), and those of a day by −0.02 to +0.01, except `adjustable-gates`, 1 day, which is worse: 0.74–0.90%
instead of 0.69–0.74%. `mixed-valley`, 1 day, reaches 0.01% in 7–8 seconds instead of 13–17.

**Planes before the tree.** Older numbers decided how the linear programs before the tree begin: two rounds
and a fifth of the time for the first rough prices, three tangents for each end of a tunnel, seven for each stored volume,
planes at three loads of each unit, and grids of 40 flows, 12 heads and seven slopes to cut off a solution. Now:

- Before the first solution each law gets tangents until one more would change it by less than its part of the
  error that the first linear program serves (`enclose`). The scale is the energy of the greatest flow over the whole
  drop of the watercourse, which also exists without units or prices.
- The plane that cuts off a solution is the lowest one there above all corners of the cells that bound the power. This is a
  convex problem in one slope, solved exactly in a few steps (`PowerSurface::touching`). A tree node solves it
  again on its range of flow.
- Another round of rough prices follows while the last one lowered the bound by more than a tenth of its distance
  to the known income.

Each pair ran side by side on two cores each, one to four times:

| Case, target 0.01% | Time (s) | Gap before | Gap now |
| --- | ---: | ---: | ---: |
| `small-forebay`, 1 day | 15 | 0.020% | 0.010% after 5–6 s |
| `adjustable-gates`, 1 day | 15 | 0.79–0.90% | 0.88% |
| `mixed-valley`, 1 day | 15 | 0.010% after 5–7 s | 0.010% after 8 s |
| 16 January 2023, 1 day | 15 | 1.10% | 1.10% |
| 11 July 2022, 1 day | 15 | 0.23% | 0.22% |
| 5 June 2023, 1 day | 15 | 0.10% | 0.11% |
| `small-forebay`, 7 days | 30 | 2.07% | 1.96% |
| `adjustable-gates`, 7 days | 30 | 2.34% | 2.36–2.41% |
| `distributed`, 7 days | 30 | 0.66% | 0.68% |
| 15 April 2020, 7 days | 60 | 0.92% | 0.89% |
| 15 March 2024, 7 days | 60 | none (3.6% above) or 3.4% | 3.0–3.3% |
| The same, from a known schedule | 15 | 43% | 18% |
| The same, from a known schedule | 45 | 3.0% | 3.1% |
| `small-forebay`, 7 days, from a known schedule | 20 | 2.19% | 1.99% |
| `small-forebay`, 1 day, bound only | 15 | 0.087% | 0.081% |

What the parts are worth:

- Without planes for tunnels and units before the first solution, the first plan of `distributed` earns 483,715 instead of
  492,370, and the week ends at 1.2 to 2.6% instead of 0.66%.
- Tangents to the power at the solution itself instead of the lowest plane: the week of `small-forebay` 3.2% instead of
  2.1%, March 2024 5.7% instead of 2.9%. Power is not concave at part load.
- Planes ten times as close before the first solution only make the linear programs slower: April 2020 had 2.1% instead of
  1.0% after 50 seconds.
- Planes that bound all units of a plant together at their common head are gone, with 230 lines. They mattered near 0.01%
  only: `mixed-valley` stays at 0.009% for one day, where it reached 0.006%, and at 0.055% instead of 0.045% for two days.
- A first version sampled the power up to the edge of the reachable heads, while the constant of a plane covers whole cells
  beyond it. At the greatest head, where many solutions lie, it chose planes up to 0.3 MW too high. A test that each plane is the
  lowest at its own point found this.

Left are numbers that set the resolution of a table (cells in `surface.rs`, segments in `curves.rs`, the sample in
`passages.rs`) or end a loop whose result is valid wherever it stops (`passages.rs`, `ranges.rs`, `spill.rs`).

Without one part at a time, before both changes and when laws were still ranked by multipliers (see “What did
not help”), the gap after 15 seconds of a day or 30 of a week:

| Left out | `small-forebay`, 1 day | `adjustable-gates`, 1 day | `mixed-valley`, 1 day | `small-forebay`, 7 days |
| --- | ---: | ---: | ---: | ---: |
| Nothing | 0.02% | 0.67% | 0.010% | 2.9% |
| Narrowing at the root | 0.31% | 1.39% | 0.017% | |
| Closer lines around levels | 0.28% | 0.67% | 0.010% | |
| Closer rows for friction | 0.15% | 0.69% | 0.011% | |
| Closer planes for flow times head | 0.15% | 0.73% | 0.029% | |
| Planes for the least flow of a running unit (`product_running`) | 0.02% | 0.64% | 0.010% | 4.0% |

The last row looked worthless on every day tried, including three of Tokke–Vinje. Test weeks
as well before removing anything.

Below a complete plan the tree divides ranges only if a gap was requested. With the default options it
would go on until the time limit for a bound that nobody asked for: 60 seconds instead of 0.5 for
`tabulated_cascade`, which lowered its gap from 1.0% to 0.93%.

What remains: over a week the tree reaches few nodes, and narrowing hardly shrinks a range.
In `adjustable-gates` dozens of laws hold 2–3% of the gap each.

**Checking for a bound that is too low.** A row that cuts off good schedules also
closes a gap. To look for one, tell the bound that a known schedule earns 0.1% or 2%
less than it does. The bound must stay above the true income on the steps of the
case. Income on finer steps can exceed it without any error. Over 55 random cases of
two to eight hours this found an older error: SCIP solved the coupled equations to 1e-9, which its
linear programs just reach, and 3 of 110 runs cut off the known schedule or stopped with an
error. With SCIP's default of 1e-6 all are correct, and the median gap falls from 0.005% to 0.002%.
SCIP's bound for the coupled equations remains a floating-point result, not a proof.

We also broke rules of the tree on purpose. No test noticed when a row of one node was
declared to SCIP as valid everywhere, though it made 52 of 120 bounds of random cases with one
or two lakes too low, by up to 1.9%. `the_tree_never_cuts_off_a_known_schedule` now searches
twelve of these.

**An error in one of about 3,000 searches.** SCIP stopped with `InvalidResult` when every
decision was fixed at the root and the time for narrowing ran out before a range changed. It shows
the solution of a linear program to our handler only once, so the handler may report a
change only if there was one.

**A solvable case called infeasible.** If no plan is possible on the steps of the case, dispatch
may still find a schedule on finer ones. The search did not wait for it when the tree had
finished first: 80 of 800 runs on a busy machine ended with "no schedule". Now it waits, and
none of 200 did.

**Income on finer steps.** A schedule may keep a limit only on finer steps than those of the case.
Its income used to end the search, although the bound does not concern it. In the case of issue 247 this gave 153.13
instead of 198.12 in 83 of 300 runs. Now dispatch reports the income on the steps of the case separately, and only
this one ends the search or part of the tree: 198.12 in 100 of 100 runs. It has a type of its own, `CaseIncome`,
which only reconstruction on the steps of the case gives. A first test of this rule passed even when we broke the
rule on purpose. The present one counts the plans that the search tries: 64 with the rule, 12 without it. If only
the income on finer steps is known, it still narrows the volumes, since the bound is then the larger of the two. If both are
known, the one on the steps of the case does: on two cases of three and four hours, an income overstated by 0.5 to
100% ended the search within 0.03 seconds, with a bound 0.4 to 1.7% above the income instead of 0.05 to 0.2%.

**A second pass that depended on timing.** A first schedule narrows the volumes for a second pass. For a while this ran
only if the first schedule arrived before the tree began, so the gap of one small case was 1.9% in one run and 0.1% in the next.
Now the second pass runs whenever the first began without a schedule, has not reached the gap and leaves time.

**Rivers in series.** Below a reach with a spread of travel times the flow arrives as a
ramp, and the next river can be fullest within a step. Verification checked that peak, but
the planner and the dispatch limited only means, so 131 random cases with a feasible
schedule returned none. With the limit on the polynomial of the flow all are solved.
After two such reaches the flow is a parabola. In a six-hour case with an exact optimum of
1088.02, limiting its coefficients gave a schedule of 1080.00 and the ends of its pieces a
bound of 1224.00. Cutting curved pieces into 2, 3, 4 and 8 parts leaves gaps of 2.7, 1.5,
0.4 and 0.2%, and we use four. Four alternated 12 s runs showed no difference on Tokke–Vinje
over one and seven days and two synthetic weeks, and 0.008% less income on `distributed`.

## What did not help

| Idea | Result |
| --- | --- |
| Let SCIP's pseudocosts choose which range to divide and where | `adjustable-gates`, 1 day, 0.88–0.90% against 0.79–0.84% when the gain is computed from the laws. It needs many divisions to learn what one evaluation of the laws tells |
| Choose decisions and ranges in one pseudocost ranking | 0.88%, as when decisions come first |
| Worth of an error in head at the greatest flow instead of the present one | `adjustable-gates`, 1 day, 0.90% against 0.79%: errors at nearly closed gates came first |
| Divide a range at the solution, but at least a fifth from its ends, instead of halving it | `adjustable-gates`, 1 day, 0.88% against 0.79%, in one pair of runs; no difference on `small-forebay` |
| Skip the ends of ranges that a solution already reaches when narrowing | A tenth fewer linear programs. While probing, SCIP returns ends of ranges as the solution until its first linear program is solved, which skipped the wrong ones |
| Lower bounds from SCIP's multipliers without setting those of missing limits to zero | A multiplier of $10^{-17}$ times SCIP's infinity $10^{20}$ made most bounds useless: `adjustable-gates`, 1 day, 1.13% |
| More strong branching at the root (SCIP's default instead of 1,000 extra iterations) | No difference on three days and a week, so the setting is gone |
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
| Search each day of a known schedule's bound on its own, joined by prices on the stored water | Synthetic weeks 2.67% → 1.97% (`small-forebay`) and 2.36% → 2.21% (`adjustable-gates`). Four weeks of Tokke–Vinje moved by 0.001 points at most, for several hundred lines of code |
| For these days: 48-hour windows, 6 hours of overlap, stored water priced by energy, prices from a program near the schedule | No better, on `small-forebay` |
| Hold stored energy from below by closer tangents at a node too | Nothing on four of five days, `adjustable-gates` 0.70% → 0.76–0.93%. Since the change under “Planes before the tree” this is in use: without it and without such cuts for the whole case, four of five weeks are 0.04 to 0.09 points worse |
| Narrow the range of a lake's head at a node to that of its volumes, divide the volume in place of the head, or leave lake heads out of the narrowing at the root | No difference beyond the spread between runs |
| Improve a completed plan further by small moves of all its states in a linear program, each step dispatched | No gain once stations take turns, in the cases of “Closing the gap of single days” |
| Rank laws by the multipliers of their rows instead of by the size of the error times the price of water | One day of `adjustable-gates` 0.75% → 0.66% in three runs each, nothing elsewhere, for 90 lines of code |
| Seek the highest and lowest volume of Våmarvatn and Førsvatn by linear programs | With the plan kept, the bound of the March 2024 week fell from 2.76% to 2.57% with 84 programs of 2 to 3 s. Narrowing all lakes again gives 2.31% without any |
| Complete a station's plan under the laws near a simulation, or improve it further | It returned the old plan, or took 10 to 15 s without gain. Dispatch corrects the flows of a rounded plan anyway |
| Separate violated laws again within a station's turn | 0.5% less income in the March 2024 week and 0.1% less in April 2020, as each turn took longer |
| Tighten flow ranges by [auxiliary optimizations](https://doi.org/10.1007/s10898-016-0450-4) | 60 seconds without narrowing the main tunnel |

One known weakness remains. A dispatch can end where every small change raises
the violation, although a schedule exists elsewhere, for example for a lake whose
level falls 50 m over 18,000 m³ within an hour, where only the lowest flows obey
the power limit.

## Water values before uncertain days

The method is in the paper under "Planning under uncertain prices and inflows". All prices and
floods below are invented. Errors are one standard error of a paired difference.

### One day with cuts against longer plans

A lake of 400 million m³ has a fixed water value, above a pond that spills when it is full. Each
morning shows the price level of the day (32, 48 or 64) and whether a flood of two days has
begun, with a probability of 12% a day. Income over 80 paths of 20 days, measured before #238:

| Value of the pond tonight | Pond of 2.2 days | Pond of 0.6 days |
| --- | ---: | ---: |
| Mean forecast, common end, income | 936,297 | 904,431 |
| Mean forecast, own 14 days | −17,303 ± 1,263 | −6 ± 17 |
| Day by day, common end | +3,087 ± 813 | +922 ± 504 |
| Twelve sampled futures, common end | +2,485 ± 596 | +310 ± 279 |
| Day by day, half the flood probability | +1,034 ± 170 | −506 ± 133 |
| Day by day, twice the flood probability | +1,311 ± 1,017 | −276 ± 877 |
| Mean forecast, half the flood probability | −25,944 ± 1,709 | −1,274 ± 242 |
| Mean forecast, twice the flood probability | −647 ± 251 | +470 ± 704 |

"Common end" looks five days ahead to one end value, from a recursion over 14 more days. It also
values the water left on day 20 for all, which favours the methods that use it. The last four
rows look ten days ahead.

- Most of the gain comes from an end value that knows about floods. A mean forecast on twice
  the true flood probability recovers it too, but the right amount must be found by simulation.
- One day with cuts earns as much as a plan for the whole week, and solves ten times faster.
  Constant water values lost 0.2 to 0.3% in a week whose pond empties within a day.
- Sampled futures took 12 to 17 times as long to value as the recursion and were no better.
- Solves of two to four days often left gaps of 20 to 120 after 4 to 8 s, and those of one day
  about 10 after 0.15 s. So work backwards one day at a time.
- Place samples above the crest and near the bend. Without one above it, the cuts
  overvalued water there by up to 2,129.
- Value the water left after the last day by something that knows about floods. A constant end
  value rewarded the mean forecast for ending with a full pond, and cut the measured gain from
  10,219 to 2,795.
- Weight paths by their probabilities if floods are over-represented. Without weights the gains
  looked up to twice as large or changed sign.

### Probabilities from one day to the next

A small exact dynamic program, not Straum, measured what the assumed chain loses in a world that
does not obey it. An archive of 365 days, reservoirs that empty in two and six days:

| Forecast | As given, 2 days | Corrected, 2 days | As given, 6 days | Corrected, 6 days |
| --- | ---: | ---: | ---: | ---: |
| Reliable, full distribution | 0.08% | 0.42% | 0.04% | 0.33% |
| Percentiles 1 to 99 | 0.04% | 0.30% | 0.02% | 0.24% |
| Percentiles 10 to 90 | 0.09% | 1.39% | 0.17% | 0.92% |
| Ensemble of 50 | 0.30% | 0.36% | 0.19% | 0.23% |
| Ensemble of 10 | 1.09% | 1.09% | 0.66% | 0.70% |
| Spread 30% too narrow | 0.17% | 0.74% | 0.19% | 0.53% |
| Price 8% high, floods 30% low | 2.71% | 0.42% | 2.05% | 0.33% |

The correction maps each forecast value to the archived outcome of the same rank. Independent days
lost 0.21% and 0.10%, and 500 sampled futures 0.61% and 0.19%.

- An error of 0.1 in a day-to-day correlation of 0.8 cost at most 0.3%. Independent days
  cost up to 4.7% at a true correlation of 0.95, with floods seen only on the day.
- Tomorrow's forecast in the state changed the loss by −0.05 to +0.12 percentage points.
  Where floods last one day and nine of ten are announced the evening before, it reduced it from
  0.45% to 0.16% for the smaller reservoir, and not for the larger one.
- Its parameters are hard to estimate. The size of forecast updates against the surprise of the
  day gave noise on 60 days, and the variance of the surprise, taken as what the other terms
  leave of one, was negative for up to 29% of the archives.
- With Straum on the lake and ponds above, over 60 paths of 14 days, nine bands earned 533 ± 258
  (0.05%) less than the true probabilities with the slow pond, and a mean forecast 3,094 ± 890
  less.

### The implemented `value_future`

The walk over the sides of the convex hull failed for some regular grids, such as 3 × 13 and 4 ×
5 samples. The first side was accepted when no sample lay more than 1e-10 above it. That is 1%
of the amount by which incomes are moved to separate samples in a common plane, so the first
side could miss the hull, and then the walk never closed. Accepting only rounding, 1e-13, finds
one to three cuts for all tested grids with flat, linear and capped incomes. Strictly concave
incomes need more steps: over 20,000 for 4 volumes of each of five reservoirs, so the limit is
now 100,000.

We ran `python/examples/uncertain_days.py` day by day: 60 paired paths of 10 days, four days
ahead, a pond that its station empties in about a day, and an absolute gap of 30 for each
schedule. Water left on the last day has the seasonal value in all cases. Forecasts were
computed for the nearest of 25 states of the made-up world. Errors are one standard error of the
paired difference.

| Value of the pond tonight | Income against nine states |
| --- | --- |
| Nine states of price and inflow | 494,808 |
| One band, which is a mean forecast | -129 ± 134 (0.03%) |
| Fixed seasonal water value | -2,676 ± 337 (0.54%) |

- The gain over a mean forecast is not resolved, since the gaps alone permit 300 over ten days.
  Prices change slowly in this example and floods are mild. The paper has cases with rarer,
  larger floods, where the mean forecast loses more. Try one band first: it needs a ninth of the
  schedules.
- 180 schedules take 35 s on four processors, with two solved at a time. Each search has threads
  of its own. Before the upper bound was rewritten in #255 they took 19 s, with the same
  incomes. Without `value_future`, 27 single days of the same lake and pond to a gap of 0.3%
  went from 2.5 s to 4.7 s in all between #258 and #260. We have not looked for the cause. Small
  cases are solved by the hundred here, so they are worth timing when the bound changes.
- An absolute gap is needed. The objective of a day counts the change of the water value and can
  be near zero, so a relative gap then asks for more than the time steps can resolve.
