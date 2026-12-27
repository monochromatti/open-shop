# OpenSHOP user guide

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
use openshop::{ScheduleCase, SchedulingProblem, SolveOptions};

fn optimize(case: &ScheduleCase) -> Result<(), openshop::Error> {
    let mut problem = SchedulingProblem::new(case)?;
    let schedule = problem.solve(&SolveOptions::default())?.schedule;
    if schedule.validation.feasible {
        println!("Objective: {}", schedule.objective);
    }
    Ok(())
}
```

See the [native reservoir example](../examples/reservoir.rs)
and [JSON watercourse example](../examples/schedule.rs). Run the
latter with your own file and wall-clock allowance in seconds:

```sh
nix develop -c cargo run --release -p openshop --example schedule -- case.json 60
```

| Method | Purpose |
| --- | --- |
| `solve(&options)` | Search over discrete choices and nonlinear dispatch, starting from saved controls. Returns the schedule and the timed search steps. |
| `solve_with_gap(&options, gap)` | The same search, until a case-wide objective bound is within `gap`. Saves the schedule only then. |
| `start_from(controls)` | Start the next solve from supplied controls. |
| `refine(&controls, &options)` | Improve continuous dispatch with discrete choices fixed. Retain a better verified starting schedule. |
| `reconstruct(&controls)` | Solve the hydraulic equations for prescribed controls, without optimization. |
| `validate_replay(&schedule, &accuracy)` | Independently reconstruct on finer time partitions and compare integration error. |

Use a result only if `schedule.validation.feasible`. A reconstruction checks
feasibility on its own grid; when checking replay yourself, require both
`fine.validation.feasible` and `error.converged()`. Neither establishes global
optimality or a continuous-time error bound. `SolveOptions` sets the time
allowance, iteration limit, nonlinear tolerance and time accuracy.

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
a saved schedule sets the value to exceed. The search stops at a gap of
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
continuous relaxation of the linear master, and OpenSHOP recomputes an upper
bound from those row prices, including any residual in the dual equations.
SCIP can tighten it within the remaining allowance.
`BoundScope::ScheduleUnitCommitment` fixes the supplied unit states; both scopes
enforce case prescriptions. The report gives the reconstructed value, the best
upper bound, absolute and relative gaps, and `coupled_upper_bound` from the
nonlinear pass when available. `improve_with_bound(&schedule, scope, &options)`
improves the schedule with the ordinary search and returns it with its bound.

To require a gap before saving a plan:

```rust,ignore
let options = openshop::SolveOptions { time_limit: 30., ..Default::default() };
let report = problem.solve_with_gap(&options, 0.05)?;
match report.verified {
    Some(result) if result.bound.relative_gap <= 0.05 => save(result.schedule),
    Some(result) => println!("gap {} too wide", result.bound.relative_gap),
    None => println!("no verified schedule below {}", report.upper_bound),
}
```

The gap is `(upper_bound - feasible_value) / max(1, abs(feasible_value))`,
checked after reconstruction and finer replay. The report holds the best
verified schedule with its bound even when the gap exceeds the target, and the
search tightens the bound in the time that is left, but only a schedule within
the target becomes the saved plan. `verified` is absent if no schedule passed,
which does not prove infeasibility. Invalid inputs, failed solver calls and the
absence of any finite bound are errors. All stages share one cooperative
allowance: model translation and native solver calls may finish after it.
`first_verified` includes rechecking a saved plan.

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
let first = problem.solve(&options)?.schedule;
problem.advance(executed_through)?;
problem.update(|inputs| inputs.prices = new_prices)?;
let next = problem.solve(&options)?.schedule;

let checkpoint = serde_json::to_vec(&problem)?;
let mut restored: SchedulingProblem<'static> = serde_json::from_slice(&checkpoint)?;
let next = restored.solve(&options)?.schedule;
```

A rejected update leaves the previous problem intact. Compatible control axes
retain the previous start. `problem.schedule()` returns the latest verified
schedule for the current inputs; `set_schedule` imports a plan after
reconstruction and replay. `start_from` only suggests controls for the next solve, such as those that
`controls.for_case(&old_case, &new_case, shift)` takes from another horizon. They
are reconstructed on the steps of the case, refined where a hydraulic step fails,
and dropped if they cannot be simulated.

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

A `Reading` is the quantity, measure and window of a limit without its bounds, and a
`Limit` holds one. `problem.observe(&schedule, &readings)?` measures each reading on
a schedule of the problem's case. Each value is what the bounds of a limit with the
same reading are compared with, in the unit of the limit:

```rust,ignore
use openshop::{Measure, Quantity, Reading, Window};

let power = Reading::new(Quantity::Power(vec!["Station".into()]))
    .window(Window::Periods(vec![0., 12., 24.]));
let ramp = Reading::new(Quantity::Storage("Lake".into())).measure(Measure::Rate);
let [power, ramp] = problem.observe(&schedule, &[power, ramp])?.try_into().unwrap();
// power.windows == [[0., 12.], [12., 24.]]; power.values are mean MW.
```

| Quantity | Value in a window |
| --- | --- |
| Flow, power | mean, m³/s or MW |
| Storage, level, opening, running, open gates | at the beginning |
| Head | mean level difference, as head limits compare it |

A change is the end less the beginning for a state, and for a mean the mean less
that of the window before; a rate is the change per hour, between interval middles
for a mean. The first change of a flow or power counts where the histories of its
objects give the interval before the start. A range is the greatest less the least
value. `Window::Always`, and storage or level without a window, give the course on
the schedule's own steps: values at moments for storage and level, held values for
the rest. Unlike limits, readings accept any measure that has a meaning, such as
the storage in each interval, a rolling mean of one unit, or the level of a boundary.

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
for two additional linear programs that distinguish removal from addition.

A feasible plan can still have profitable changes to its continuous controls.
The stationarity residual measures first-order improvement in scaled
dispatch coordinates. A nearly binding limit can hide profitable movement
if its multiplier is large. The complementarity residual sums the absolute
products of the multipliers and the original slacks, relative to the most
that the largest machine earns in one interval. If either residual exceeds `options.tolerance`, `prices()`
returns `None` and directional queries fail. Each directional solve also
checks its own stationarity and complementary slackness.

At an interior discharge knot of a linearly interpolated turbine efficiency
curve, the marginal output for decreasing flow can differ from that for
increasing flow. The pricing program bounds both possibilities. This can
overstate the stationarity residual. Before reporting a directional value,
OpenSHOP checks that the flow changes use the correct slopes and still
attain the predicted gain. If this check fails, `directions` returns an error.
This treatment concerns exact discharge knots. Nearby points use their
current segment, and other table coordinates retain their usual derivatives.

An infeasible linearization or failed numerical solve returns an error.
These checks apply to the entire dispatch. They cannot establish local
uniqueness, global optimality or accuracy across changes in commitment.

Run `cargo run --release --example inflow_values -- CASE.json SCHEDULE.json`
to print both residuals and the price matrix as JSON. A null matrix means
the schedule failed at least one check.
