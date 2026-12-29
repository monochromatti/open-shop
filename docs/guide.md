# Straum user guide

How to solve a case, check and bound the result, and continue or save a
planning session. [Describing a watercourse](watercourse.md) covers the inputs.

Storage and river inventory use m³; discharge m³/s; head and elevation metres;
time hours; power MW; electricity prices currency/MWh. Names identify
watercourse connections. Input collection order determines result row order.

## Solve a case

Construct a `ScheduleCase::new(system, grid, prices)` with one price for each interval
of the grid, add limits, and prepare it once. Inflows and boundary levels belong to
the system; all of them [may change over time](watercourse.md#values-over-time).

```rust,no_run
use straum::{ScheduleCase, SchedulingProblem, SolveOptions};

fn optimize(case: &ScheduleCase) -> Result<(), straum::Error> {
    let mut problem = SchedulingProblem::new(case)?;
    let report = problem.solve(&SolveOptions::default())?;
    if let Some(schedule) = report.schedule {
        println!("Objective: {}", schedule.objective);
    }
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
| `solve(&options)` | Search over discrete choices and nonlinear dispatch, starting from saved controls. Returns the best verified schedule, any upper bound, and the timed search steps. |
| `start_from(controls)` | Start the next solve from supplied controls. |
| `refine(&controls, &options)` | Improve continuous dispatch with discrete choices fixed. Retain a better verified starting schedule. |
| `reconstruct(&controls)` | Solve the hydraulic equations for prescribed controls, without optimization. |
| `validate_replay(&schedule, &accuracy)` | Independently reconstruct on finer time partitions and compare integration error. |

A schedule returned by `solve` has already passed reconstruction and finer
replay. A plain `reconstruct` checks feasibility on its own grid; when checking
replay yourself, require both `fine.validation.feasible` and
`error.converged()`. Neither establishes global optimality or a continuous-time
error bound. `SolveOptions` sets the time allowance, optional target gap,
search scope, iteration limit, nonlinear tolerance and time accuracy.

| Error | Meaning |
| --- | --- |
| `TimeLimit` | The allowance ran out before any result. |
| `Infeasible` | No schedule keeps every limit at the times where the operating grid allows changes. A small pond without a spillway is a common cause: it must hold a release that arrives or stops within an interval. |
| `NoSolution` | The search ended without a verified candidate. |
| `Numerical` | A singular or nonfinite evaluation. |

`solver_status` reports how the nonlinear dispatch stopped: `optimal`,
`acceptable` (no small change raises income by more than the accuracy, or the
solve only returned to its limits; stationarity unverified), `stalled` (no step
of any length helped), `iteration_limit`, `local_infeasibility`, `time_limit` or
`evaluation_error`. Only the first two count as `converged()`. Check physical
validation separately.

The `SolveReport` of `solve` holds the `schedule`, `first_verified`, when a
schedule first passed reconstruction and finer replay, and `elapsed`, both
measured after case preparation. `report.events` lists each finished `WarmStart`, `Dispatch` and
`Refinement` step; a step with a schedule carries a `Trial` with `verified`,
objective, iterations and `solver_status`. The JSON example prints these to
standard error.

One `solve` call chooses commitments, restores hydraulic feasibility and
refines income. One search tree covers unit states, listed gate positions and
river operating states, and every operating interval is available for
switching. Nonlinear dispatch and replay value complete plans in parallel, and
a saved schedule sets the value to exceed. A plan that is the best so far is
dispatched once more, as accurately as possible, while the search goes on. The search stops at a gap of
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

## Objective bounds

`problem.objective_bound(&schedule, BoundScope::Case, seconds)?` reconstructs
the schedule and bounds the income of every schedule on the time steps of the
case. With a verified plan and finite variable bounds, PIQP first prices the
continuous relaxation of the linear master, and Straum recomputes an upper
bound from those row prices, including any residual in the dual equations.
SCIP can tighten it within the remaining allowance.
`BoundScope::ScheduleUnitCommitment` fixes the supplied unit states; both scopes
enforce case prescriptions. The report gives the reconstructed value, the best
upper bound, absolute and relative gaps, and `coupled_upper_bound` from the
nonlinear pass when available.

To require a gap before saving a plan:

```rust,ignore
let options = straum::SolveOptions {
    time_limit: 30.,
    max_relative_gap: Some(0.05),
    ..Default::default()
};
let report = problem.solve(&options)?;
match (report.schedule, report.bound) {
    (Some(schedule), Some(bound)) if bound.relative_gap <= 0.05 => save(schedule),
    (Some(_), Some(bound)) => println!("gap {} too wide", bound.relative_gap),
    (Some(_), None) => println!("verified schedule, no finite bound in time"),
    (None, _) => println!("no verified schedule below {:?}", report.upper_bound),
}
```

The gap is `(upper_bound - feasible_value) / max(1, abs(feasible_value))`,
checked after reconstruction and finer replay. The report holds the best
verified schedule even when its gap exceeds the target or time runs out before
the first finite bound, and the search tightens a finite bound in the time that
is left, but only a schedule whose finite bound meets the target becomes the
saved plan. `schedule` is absent if no schedule passed, which does not prove
infeasibility. Invalid inputs, infeasibility, solver failures and a time limit
before any verified schedule or finite bound are errors. All stages share one
cooperative allowance: model translation and native solver calls may finish
after it. `first_verified` includes rechecking a saved plan.

The bound covers all permitted commitments, whichever plans were tried, but
only on the time steps of the case, not finer steps or continuous time. A
schedule that needs finer steps to pass replay is therefore compared through
`bound.value_on_case_steps`, the income of its controls on the case's steps.
This differs from `bound.feasible_value` by the time-step error, and is `None`
if those controls miss a limit on the case's steps; the gap then uses
`feasible_value`. Ask for a gap no smaller than the time-step error. Adjustable
gates need no decision of their own: the search chooses their discharge, and
dispatch optimizes the opening held in each interval. The
[benchmark notes](solver-experiments.md) show how to check a cold search or a
saved schedule.

## Update, continue and save a problem

Reuse the same problem after input changes or execution of a schedule:

```rust,ignore
let mut problem = SchedulingProblem::new(&case)?;
let first = problem.solve(&options)?.schedule.expect("verified schedule");
problem.advance(executed_through)?;
problem.update(|inputs| inputs.prices = new_prices)?;
let next = problem.solve(&options)?.schedule.expect("verified schedule");

let checkpoint = serde_json::to_vec(&problem)?;
let mut restored: SchedulingProblem<'static> = serde_json::from_slice(&checkpoint)?;
let next = restored.solve(&options)?.schedule.expect("verified schedule");
```

A rejected update leaves the previous problem intact. Saved controls warm-start
the next solve across any input change — prices, inflows, planned production or
other limits, terminal water values or cuts, static watercourse properties, and
changed or longer time windows — mapping by component name when the grid or
components change. `problem.schedule()` returns the latest verified schedule for the
current inputs; `set_schedule` imports a plan after reconstruction and replay.
`start_from` supplies controls for the next solve, such as those that
`controls.for_case(&old_case, &new_case, shift)` maps from another horizon or
variant. Controls are adapted to the new case's allowed unit states and gate
positions, reconstructed on the steps of the case (refined where a hydraulic
step fails), and repaired by nonlinear dispatch in parallel with the commitment
search if the new inputs make the previous flows infeasible.

Serde saves inputs, executed history, controls and time partitions, not a live solver
session. Use durable application storage.

Advance at an operating boundary after the start with
`problem.restart_case(&schedule, time)`. The elapsed prefix becomes storage,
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
native time partition in `Schedule.time`. Use the following accessors:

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

## Economic accounting

`problem.objective_components(&schedule)?` recomputes energy revenue, inventory
value and each cost from the schedule arrays and prepared operating inputs.
Its `total()` gives the objective in the case's currency. Reconstruction and
finer replay are separate physical checks.

`energy_conversion_factor(head, efficiency)?` gives MWh per m³ at a supplied
reference head and combined efficiency. `volume_water_value(price, factor,
downstream_value)?` converts a reference energy value to currency per m³.
Use zero downstream value when the conversion already covers the full path.

`schedule.limits` lists the cost of each [limit](watercourse.md#limits) that was exceeded.

### Local inflow values

To ask what an extra cubic metre would earn at a particular reservoir and
time, analyze a solved schedule from the same case.

```rust
let values = problem.inflow_values(&schedule, &options)?;
if let Some(prices) = values.prices() {
    let shadow_price = prices[0][0];
    let (loss, gain) = values.directions(0, 0)?;
    println!("shadow price {shadow_price}, loss {loss}, gain {gain}");
}
```

Rows follow reservoir order and columns follow the original operating
intervals. Each entry uses currency per m³ of physical inflow spread uniformly
across that interval. The calculation holds initial storage, the external
terminal valuation, the hydraulic mesh and discrete decisions fixed. It uses
the derivatives of the nonlinear dispatch at the supplied schedule. It does
not rerun the commitment search or change the saved schedule.

One sparse linear program estimates all shadow prices. At the onset of spill,
adding water can earn nothing while losing water reduces future income.
The single price can lie anywhere between those values. Use `directions`
to distinguish removal from addition. It solves a linear program for each,
and a few more where their slopes differ.

A feasible plan can still have profitable changes to its continuous controls.
The stationarity residual measures first-order improvement in scaled
dispatch coordinates. A nearly binding limit can hide profitable movement
if its multiplier is large. The complementarity residual sums the products of
the multipliers and the slacks, relative to the most that the largest machine
earns in one interval. If the first exceeds a hundred
times `options.tolerance`, or that tolerance itself where a loss and a gain can
differ, or if the second exceeds it, `prices()` returns `None`,
and `directions` fails if the controls do have a profitable change. Each directional solve also checks its
own stationarity and complementary slackness.

At an interior discharge knot of a linearly interpolated turbine efficiency
curve, the marginal output for decreasing flow can differ from that for
increasing flow. The same holds where a reservoir crosses a knot of its level
table, or the sill of an outlet, at the time of a step or a change in the
filling rate of another reservoir. The two count as simultaneous when the net
head differs so little between them that a limit binds at both.
`directions` compares the slopes on both sides and reports the best actual
change in each direction. A gain can then be worth more than a loss. No single
price exists in that case, and `prices()` returns `None`.
Discharge must lie exactly on its knot. Nearby points use their current
segment, and other table coordinates retain their usual derivatives. Values are
unreliable where a reservoir crosses a knot within about 10⁻⁶ hours of the end
of the horizon or of a change in its own filling rate.

A schedule whose storage or heads do not follow from its controls, or that
exceeds a limit in replay, returns an error, and so does a failed numerical solve.
These checks apply to the entire dispatch. They cannot establish local
uniqueness, global optimality or accuracy across changes in commitment.

Run `cargo run --release --example inflow_values -- CASE.json SCHEDULE.json`
to print both residuals and the price matrix as JSON. A null matrix means
the schedule failed at least one check.
