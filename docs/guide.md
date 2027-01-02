# Straum user guide

How to solve a case, learn why a search failed, check and bound the result, and
continue from a schedule. [Describing a watercourse](watercourse.md) covers the inputs.

Storage and river inventory use m³; discharge m³/s; head and elevation metres;
time hours; power MW; electricity prices currency/MWh. Names identify
watercourse connections. Input collection order determines result row order.

## Solve a case

Construct a `ScheduleCase::new(system, grid, prices)` with one price for each interval
of the grid, add limits, and prepare it once. Inflows and boundary levels belong to
the system; all of them [may change over time](watercourse.md#values-over-time).

```rust,no_run
use straum::{Problem, ScheduleCase, SolveError, SolveOptions};

fn optimize(case: &ScheduleCase) -> Result<(), SolveError> {
    let problem = Problem::new(case)?;
    let solution = problem.solve(&SolveOptions::default())?;
    println!("Objective: {}", solution.schedule.objective);
    Ok(())
}
```

See the [native reservoir example](../examples/reservoir.rs)
and [JSON watercourse example](../examples/schedule.rs). Run the
latter with your own file and wall-clock allowance in seconds:

```sh
nix develop -c cargo run --release -p straum --example schedule -- case.json 60
```

| Method | Purpose |
| --- | --- |
| `solve(&options)` | Search over discrete choices and nonlinear dispatch. Returns a `Solution`, or a `SolveError` that tells why there is none. |
| `search(&options)` | The same search from a start, or telling its progress, carried out by `run()`. |
| `violations(&schedule)` | What a schedule breaks, by name, time and distance. |
| `refine(&controls, &options)` | Improve continuous dispatch with discrete choices fixed. Retain a better verified starting schedule. |
| `reconstruct(&controls)` | Solve the hydraulic equations for prescribed controls, without optimization. |
| `verify(&schedule, &accuracy)` | Reconstruct the controls on the schedule's own time partitions, and replay them on finer ones. Returns a `VerifiedSchedule`, or an `UnverifiedSchedule` with what it breaks. |
| `validate_replay(&schedule, &accuracy)` | The finer schedule itself, with its integration error. |

A `Solution` holds a `VerifiedSchedule`: it keeps every limit on its own time
steps and on finer ones, and the finer steps change it by no more than the
accuracy. Only a search and `verify` create one. It reads like a `Schedule`, and
`into_inner()` gives one that can be changed. The other methods return a plain
`Schedule`. `schedule.validation` holds the errors on its own steps, and
`schedule.replay` those on finer ones, which `refine` and `verify` record and
`reconstruct` leaves empty. Neither establishes global optimality or a
continuous-time error bound.
`SolveOptions` sets the time allowance, optional target gap, search scope,
iteration limit, nonlinear tolerance and time accuracy.

`solver_status` reports how the nonlinear dispatch stopped: `optimal`,
`acceptable` (no small change raises income by more than the accuracy, or the
solve only returned to its limits; stationarity unverified), `stalled` (no step
of any length helped), `iteration_limit`, `local_infeasibility`, `time_limit` or
`evaluation_error`. Only the first two count as `converged()`. Check physical
validation separately.

The `log` of a solution or a failed search lists each finished step in `events`,
with the schedule that it found or why it found none. `log.first_verified()` tells
when a schedule first passed every check, and `log.elapsed` how long the search took,
both after case preparation. To hear of the steps while the search runs:

```rust,ignore
let solution = problem
    .search(&options)
    .progress(|event| eprintln!("{event}"))
    .run()?;
// 0.31 s, dispatch: 5023.18, not verified: Pond.storage is 12.40 m³ above its limit at hour 7
// 0.52 s, dispatch: 5011.70, verified
```

One `solve` call chooses commitments, restores hydraulic feasibility and
refines income. One search tree covers unit states, listed gate positions and
river operating states, and every operating interval is available for
switching. Nonlinear dispatch and replay value complete plans in parallel, and
a verified start sets the value to exceed. Without a start, the search begins
again from the first schedule it verifies. The search stops at a gap of
`time_accuracy.relative_objective`, since time steps resolve income no further,
and gives no optimality guarantee; use [objective bounds](#objective-bounds) to
enforce one. Call `refine` only when the supplied discrete decisions must stay
fixed.

`Schedule::controls()` extracts operating decisions and head guesses. A
fixed-speed pump's discharge in `Controls` is a guess, since its characteristic
determines flow, and only junction entries of `HeadGuess` initialize pressure.
Guesses choose a pressure allocation when it is underdetermined; they do not
override physical equations. Absent units, rivers or tunnels leave their rows
empty, as in `Controls::default()`. See the [paper](../paper/paper.pdf) for the
method and [model scope](model-validity.md) for assumptions and limits.

## When a search finds no schedule

`solve` returns a verified schedule, or an error whose kind tells you what to do next:

| `SolveError` | Meaning |
| --- | --- |
| `Input` | The case, options or start are invalid. |
| `Infeasible` | Proven: no schedule keeps every limit on the operating grid and time steps of the case. Relax a limit, or divide the intervals. |
| `NoSolution` | No attempt passed verification, but a schedule may exist. Allow more time, or see what stands in the way. |
| `Failed` | An equation or a solver library failed, as its `cause` says. |

A small pond is a common cause of `Infeasible`. The proof allows one flow for each time
step, so the pond must hold a release that arrives or stops within an interval, even if a
tunnel or spillway would pass it on. A search from a start also tries finer time steps and
may still find a schedule. If not, it can take all of its time before it reports the proof.

All but `Input` carry a `FailedSearch`: the `log`, any `upper_bound`, whether the search
was `out_of_time`, and the `nearest` attempt, which broke its limits the least:

```rust,ignore
match problem.solve(&options) {
    Ok(solution) => save(solution.schedule),
    Err(SolveError::NoSolution(search)) if search.out_of_time => retry_with_more_time(),
    Err(error) => eprintln!("{error:?}"), // and what else the nearest attempt breaks
}
```

What the nearest attempt breaks is a clue to the limits in conflict, not a proof. An
infeasible case can be refused before any attempt, and `nearest` is then `None`. As
`Display`, an error has the worst violation only. `Debug`, which `unwrap` and a failing
`main` print, lists the others too.

A `Violation` has the name of the broken limit, or of an object and its quantity where
its own range is broken: `Pond.storage`, `Unit.flow`. Its `amount` is positive above the
limit and negative below it, in `unit`. Each name appears once, where it is farthest
outside, and the greatest distance relative to the scale of its quantity comes first.
`since` is when it is first broken: a reservoir that runs empty also spoils the head and
power after it, so what breaks first is often the cause.
`problem.violations(&schedule)` gives the same for a schedule from `reconstruct` or
`refine`. If it keeps every limit on its own time steps, finer ones show where it does
not between them.

## Objective bounds

`problem.objective_bound(&schedule, BoundScope::Case, seconds)?` reconstructs
the schedule and bounds the income of every schedule on the time steps of the
problem, which are those of the case unless `with_steps_of` made it. With a verified plan and finite variable bounds, PIQP first prices the
continuous relaxation of the linear master, and Straum recomputes an upper
bound from those row prices, including any residual in the dual equations.
SCIP can tighten it within the remaining allowance.
`BoundScope::ScheduleUnitCommitment` fixes the supplied unit states; both scopes
enforce case prescriptions. The report gives the income of the schedule, the
best upper bound, the `gap` if there is one, and `coupled_upper_bound` from the
nonlinear pass when available.

To seek a gap:

```rust,ignore
let options = straum::SolveOptions {
    time_limit: 30.,
    max_relative_gap: Some(0.05),
    ..Default::default()
};
let solution = problem.solve(&options)?;
match solution.bound.as_ref().map(|bound| bound.gap) {
    Ok(Some(gap)) if gap.relative <= 0.05 => println!("within the gap"),
    Ok(Some(gap)) => println!("gap {} too wide", gap.relative),
    Ok(None) => println!("the schedule needs finer time steps than the case"),
    Err(reason) => println!("no upper bound: {reason}"),
}
```

`max_absolute_gap` asks for an amount in the case currency instead. With both, either is enough.

In Python, `schedule = case.solve(time_limit="30s", absolute_gap=500)`
includes case preparation in the wall-clock allowance and returns the best
independently verified schedule available. Read `schedule.stop_reason`:
`StopReason.GAP_REACHED` means the requested gap was certified;
`StopReason.TIME_LIMIT` means the wall-clock allowance expired;
`StopReason.SEARCH_FINISHED` means the search ended without
certifying a requested gap (or no gap was requested). A returned schedule can
have no bound. If no verified schedule was found, `solve` raises
`NoSolutionError`; proven infeasibility and invalid input have their own
errors. Work already in progress at the deadline may take longer to unwind;
the caller does not wait for it.

The gap is `(upper_bound - value) / max(1, abs(value))`, where `value` is
`gap.objective`, the income of the schedule's controls on the time steps of the
case. The solution holds the best verified schedule even outside the gap, and the
search tightens a finite bound in the time that is left. Without a requested gap it ends once
every plan that could be better has a value. If all verified schedules need finer steps, no income
can be compared with the bound, and a search with a requested gap uses all its time. All stages share one
cooperative allowance: model translation and native solver calls may finish after
it.

The bound covers all permitted commitments, whichever plans were tried, but
only on the time steps of the case, not finer steps or continuous time. That is
why the gap uses the income on those steps, which differs from `bound.objective`
by the time-step error. Ask for a gap no smaller than that. If the controls miss a
limit on the steps of the case that finer steps resolve, there is no gap: other
such schedules can earn more than the bound. Bound the schedule on its own steps
instead, and search there for a better one:

```rust,ignore
let fine = problem.with_steps_of(&schedule)?;
let bound = fine.objective_bound(&schedule, BoundScope::Case, 30.)?;
let better = fine.search(&options).start(&schedule).run()?;
```

`fine` has the same case and decisions, with the steps of all pressure systems
merged. Its bounds hold for these steps only, and the better schedule can need
finer ones again. To compare two schedules, bound both with the same `fine`:
bounds on different steps are not comparable.

Adjustable gates need no decision of their own: the search chooses their discharge, and
dispatch optimizes the opening held in each interval. The
[benchmark notes](solver-experiments.md) show how to check a cold search or a
saved schedule.

## Start from a schedule and continue it

A problem does not change and remembers nothing of a solve. For new prices, inflows or
limits, prepare the changed case and start its search from the earlier schedule:

```rust,ignore
let first = Problem::new(&case)?.solve(&options)?.schedule;
case.prices = new_prices;
let next = Problem::new(&case)?.search(&options).start(&first).run()?;
```

`start` takes a schedule or controls with the objects and operating grid of the case.
For a case with others, as when the horizon advances, `start_for` maps them by name and
time:

```rust,ignore
let problem = Problem::new(&case)?;
let today = problem.solve(&options)?.schedule;

let mut rest = problem.restart_case(&today, executed_through)?;
rest.prices = new_prices;
let start = problem.start_for(&today, &rest, 0.)?;
let next = Problem::new(&rest)?.search(&options).start(start).run()?;
```

With the same clock, objects and remaining operating intervals, the start keeps its time
steps, reserve offers and heads. Otherwise only the decisions are mapped. A start is
adapted to the unit states and gate positions that the case allows, reconstructed (on
finer steps where a hydraulic step fails), and repaired by nonlinear dispatch in parallel
with the commitment search if the new inputs make its flows infeasible.

A `ScheduleCase` and a `Schedule` can be stored with Serde. To check a stored schedule,
call `verify`.

`problem.restart_case(&schedule, time)` continues from an operating boundary after
the start. The elapsed prefix becomes storage,
release, unit and gate history. Times remain absolute. A limit over a period that
has begun keeps its value and price, and the executed part counts through the
histories. Periods that have ended are dropped. A change of storage or level over a
period cannot continue after a restart within it. At the end of the horizon the
returned grid has a single time, and a new grid can follow.

`case.with_grid(refined_grid)` adds decision times without moving existing
boundaries or the windows of arrival limits. Map existing controls using
`controls.on_grid(&old_grid, &new_grid)`. Hydraulic replay does not change
decision times.

## Time axes

`Schedule.operating_grid` records the decision times. Each physical row has a
native time partition in `Schedule.time`, which also records the
`transport_substeps()` of the rivers. Use the following accessors:

| Quantity | Time edges |
| --- | --- |
| `storage[r]`, `head[n]` | `schedule.time.node(r)` or `.node(n)` |
| `unit_flow[g]`, `commitment[g]` | `.unit_flow(g)` |
| `unit_power[g]`, `unit_head[g]` | `.unit_power(g)` |
| `plant_flow[p]`, `plant_power[p]` | `.plant(p)` |
| `tunnel_flow[e]`, `tunnel_opening[e]` | `.tunnel(e)` |
| `river_withdrawal[r]` | `.river_withdrawal(r)` |
| `river_release[r]`, `river_arrival_volume[r]`, `river_storage[r]` | `.river_arrival(r)` |

Storage and river inventory use vertices; rates, power and arrival volumes use
cells. `Schedule.grid` is the union of hydraulic observation times, not the
column axis of every row. `net_power(&case)` gives interval-average net power
on the decision grid. `schedule.controls()?` extracts held commands, with
average fixed-speed-pump discharge used only as a starting guess.

## Read a schedule

`problem.observe(&schedule, &limits)?` gives what limits without bounds report of a
schedule, as `schedule.limits` does, for any measure and window within the horizon:
the storage in each interval, a rolling mean of one unit or the level of a boundary.
Flow, power and head are means over a window, and storage, level and the controls
their values at its beginning. The first change of a flow or power counts where the
histories, and any added inflow, give the interval before the start. `always()` gives the course on the
schedule's own steps.

Pressure-connected reservoirs, junctions, tunnels, level-difference channels
and fixed-speed pumps share a partition. Held adjustable discharges do not
couple instantaneous pressure equations. River feedback cycles share a
partition, and machine energy uses the intersections of its endpoint cells.
Automatic refinement operates on these local partitions; all water volumes
and operating decisions remain coupled in one nonlinear optimization.

## Plan before uncertain days

`value_future` finds what the water left tonight will earn from forecasts of the days ahead. See
[uncertain days ahead](watercourse.md#uncertain-days-ahead).

`remaining_water_value` is the value of all water left at the end, and `income_to_go()`
the income of the horizon plus that value. The total counts changes in the value of water,
so it cannot be compared between solves that start from different volumes. The income to
go can. [Cuts from sampled incomes](watercourse.md#cuts-from-sampled-incomes) needs it.

`energy_conversion_factor(head, efficiency)?` gives MWh per m³ at a supplied
reference head and combined efficiency. `volume_water_value(price, factor,
downstream_value)?` converts a reference energy value to currency per m³.
Use zero downstream value when the conversion already covers the full path.

`schedule.limits` lists the cost of each [limit](watercourse.md#limits) that was exceeded.
