# OpenSHOP user guide

Storage and river inventory use m³; discharge m³/s; head and elevation metres;
time hours; power MW; electricity prices currency/MWh. Names identify
watercourse connections. Input collection order determines result row order.

## Solve a case

Construct a `ScheduleCase::new(system, grid, prices)` with one price for each interval
of the grid, add limits, and prepare it once. Inflows and boundary levels belong to
the system; all of them [may change over time](#values-over-time).

```rust,no_run
use openshop::{ScheduleCase, SchedulingProblem, SolveOptions};

fn optimize(case: &ScheduleCase) -> Result<(), openshop::Error> {
    let mut problem = SchedulingProblem::new(case)?;
    let schedule = problem.solve(&SolveOptions::default())?;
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
| `solve(&options)` | Search over discrete choices and nonlinear dispatch. Reuse compatible retained controls. |
| `solve_report(&options)` | Solve as `solve` and return the timed search steps. |
| `bounded_report(&options, gap)` | Inspect a case-wide search without modifying the saved plan. |
| `solve_with_gap(&options, gap)` | Save only a replayed plan within a numerical case-wide objective gap. |
| `solve_from(&controls, &options)` | Start the same search from supplied controls. |
| `refine(&controls, &options)` | Improve continuous dispatch with discrete choices fixed. Retain a better verified starting schedule. |
| `reconstruct(&controls)` | Solve the hydraulic equations for prescribed controls, without optimization. |
| `validate_replay(&schedule, &accuracy)` | Independently reconstruct on finer time partitions and compare integration error. |

For an optimized result, require `schedule.validation.feasible`. A reconstruction
alone checks feasibility on its own grid. When checking replay yourself, require
both `fine.validation.feasible` and `error.converged()`. Neither establishes
global optimality or a rigorous continuous-time error bound. `SolveOptions`
controls time allowance, iteration limit, nonlinear tolerance and time accuracy.
A solve that runs out of time before it has a result returns `Error::TimeLimit`. `solve_with_gap`
returns `Error::GapNotReached` with the verified value and upper bound when
the bound is too loose. `Error::Infeasible` means that no schedule can keep every
limit at the times where the operating grid allows changes. A small pond without a
spillway is a common cause: if a release arrives or stops in the middle of an
interval, the pond must hold the difference until the interval ends. `Error::NoSolution`
means a search ended without a verified candidate, and `Error::Numerical` a singular or nonfinite evaluation.
`solver_status` reports how the nonlinear dispatch stopped (`optimal`,
`acceptable`, `stalled`, `iteration_limit`, `local_infeasibility`, `time_limit` or
`evaluation_error`). An `acceptable` stop means that no small change raises
income by more than the accuracy asked for, or that the solve only returned
to its limits. It leaves stationarity unverified. At a `stalled` point within
the limits no step of any length helped. Only `optimal` and `acceptable`
return true from `SolverStatus::converged()`. Check
physical validation separately.

`solve_report` returns the same schedule in `report.schedule`, with
`first_verified`, the time at which a step first produced a schedule that
passed reconstruction and finer replay, and `elapsed`. Both start after case
preparation. `report.events` lists each finished step with its elapsed time:
`WarmStart`, `Dispatch` and `Refinement`. A step
without a schedule carries `None`; otherwise a `Trial` gives `verified`,
objective, iterations and `solver_status`. Use the verified schedule for
income and the case-wide bound for a numerical gap.
The JSON example prints these steps and a
`solve first_verified=… elapsed=… objective=…` line to standard error.

A single `solve` call chooses commitments, restores hydraulic feasibility and
refines income. One search tree covers unit states, listed gate positions
and river operating states. Its relaxation conserves energy through
reservoirs, tunnels and units, so it accounts for friction and falling
levels. Nonlinear dispatch and replay value several complete plans at once, one
on each processor besides the one that searches. A saved schedule sets the
value to exceed.
The search stops at a gap of `time_accuracy.relative_objective`, since time
steps resolve income no further.
There is no need to call `refine` separately. That method is for studies
where the supplied discrete decisions must remain fixed.

The commitment search keeps every operating interval available for
switching. The case can impose minimum run times and other restrictions.
An ordinary solve searches for a good feasible schedule and gives no
optimality guarantee. Use [objective bounds](#objective-bounds) when
the application must enforce a gap before saving a plan.

`Schedule::controls()` extracts operating decisions and head guesses. In
`Controls`, a fixed-speed pump's discharge is a guess; its characteristic
determines flow. Only junction entries of `HeadGuess` initialize pressure.
A case without units, rivers or tunnels leaves their rows empty, as does
`Controls::default()`.
Guesses choose a pressure allocation when underdetermined; they do not override
physical equations. See the [paper](../paper/paper.pdf) for the solution method
and [model scope](model-validity.md) for assumptions and limits.

## Economic accounting

`problem.objective_components(&schedule)?` recomputes energy revenue, inventory
value and each cost from the schedule arrays and prepared operating inputs.
Its `total()` gives the objective in the case's currency. Reconstruction and
finer replay are separate physical checks.

`energy_conversion_factor(head, efficiency)?` gives MWh per m³ at a supplied
reference head and combined efficiency. `volume_water_value(price, factor,
downstream_value)?` converts a reference energy value to currency per m³.
Use zero downstream value when the conversion already covers the full path.

`schedule.limits` lists the cost of each [limit](#limits) that was exceeded.

### Coupled terminal water values

Use `ScheduleCase::terminal_values` to supply an external continuation value
for a group of reservoirs. The group replaces their scalar `water_value`
terms. Other reservoirs keep their scalar values. The default is an empty
list. Rust callers can initialize a case with `ScheduleCase::new`.

The following JSON fragment gives a reservoir a marginal value of 0.04
currency/m³ below 482,000 m³ and 0.01 above it. Both cuts give 10,000 at
that volume.

```json
{
  "terminal_values": [{
    "name": "valley",
    "slices": [{
      "cuts": [
        {"rhs": 10000, "storage": {"Lake": {"reference_mm3": 0.482, "value_per_mm3": 40000}}},
        {"rhs": 10000, "storage": {"Lake": {"reference_mm3": 0.482, "value_per_mm3": 10000}}}
      ]
    }]
  }]
}
```

For a joint value, include every participating reservoir in each cut's
`storage` map. Set absent slopes explicitly to zero. Groups must be disjoint.
Convert inputs to [SHOP's cut table conventions](https://docs.shop.sintef.energy/examples/water-values/water-values)
before loading JSON. OpenSHOP accepts normalized tables. It does not parse
native ProdRisk files. Use the income sign for `rhs` and actual volumes in
million cubic metres for `reference_mm3`. Omit references already included
in the constant. Storage in the rest of the case remains in m³.

For price dependence, set `price` in currency/MWh on every slice in
strictly increasing order. OpenSHOP computes a duration-weighted mean
over the last 168 hours, or the whole horizon when shorter. It interpolates
the two neighboring minimum incomes. Each can have a different binding cut
and number of cuts. Outside the price grid the nearest slice applies.

An optional `inflow_per_mm3` map on a cut multiplies each named reservoir's
natural inflow volume for the final week. A shorter horizon is scaled to
168 hours. To represent one inflow series shared by several reservoirs,
assign its coefficient to each connected reservoir. Include any inflow
reference adjustment in `rhs`.

Add `"transit_to": {"Reach": "Lake"}` to a group to value changes in the
reach's inventory using the price-weighted slope for Lake at initial storage.
This replaces the reach's scalar value. Supply the eventual destination
explicitly, including for multi-reach paths. Unlisted rivers retain their
own `water_value` in currency/m³.

`schedule.terminal_income` reports absolute end income, change from the
initial state, and each selected slice's price, weight and zero-based binding
cut index. Ties use the first minimum. Only the change enters
`reservoir_value` and the optimization gap. A common additive income offset
therefore leaves both the schedule objective and gap unchanged.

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

## Objective bounds

`problem.objective_bound(&schedule, BoundScope::Case, seconds)?` reconstructs
the schedule and bounds the income of every schedule on the time steps of the
case. With a verified plan and finite variable bounds, Clarabel first
prices the continuous relaxation of the linear master. OpenSHOP recomputes
an upper bound from those row prices, including the contribution from
any residual in the dual equations. SCIP can tighten this bound within
the remaining allowance. Model construction and individual solver calls can overrun the allowance.
`BoundScope::ScheduleUnitCommitment` fixes the supplied unit states; both scopes
enforce case prescriptions. The report gives the reconstructed value, best
available numerical upper bound, and absolute and relative gaps.
`coupled_upper_bound` is the nonlinear-pass bound when available.

The bound applies to that finite model, not to other time steps or the
continuous-time problem. `improve_with_bound(&schedule, scope, &options)`
improves the schedule with the ordinary search and returns the result with its
bound.

To require a numerical gap before saving a plan, give the search and
continuous dispatch a single time allowance in seconds.

```rust,ignore
let options = openshop::SolveOptions {
    time_limit: 30.,
    ..Default::default()
};
let result = problem.solve_with_gap(&options, 0.05)?;
let schedule = result.schedule;
```

The second argument is a fraction. A value of 0.05 requires a 5% gap or
better, measured as `(upper_bound - feasible_value) / max(1, abs(feasible_value))`.
The solver checks this condition after reconstruction and finer replay.
An error leaves the saved plan unchanged. Reconstruction, finer
replay, model construction and the solver share one allowance. The limit is
cooperative: model translation and native solver calls may finish after it.

Use `problem.bounded_report(&options, 0.05)?` to inspect the same search
without saving anything. Match on `report.outcome`.

- `BoundedOutcome::Verified(result)` includes the schedule and its case-wide
  bound, even when `result.bound.relative_gap` exceeds the requested target.
  Verification concerns the physical schedule. Check the gap separately.
- `BoundedOutcome::Unverified` gives only the upper bound. No schedule passed
  verification within the search. This does not prove infeasibility.

If an optional tightening pass times out before finding a finite dual bound,
the search retains its earlier upper bound.
Invalid inputs, failed solver calls and absence of any finite upper bound
still return errors. The report times start at the search, after case preparation.
`first_verified` includes rechecking a saved plan and is absent if no plan was
verified.

`bounded_report` and `solve` run the same search. They differ in the gap at which
they stop, and `bounded_report` tightens the bound in the time that is left.

The bound concerns the time steps of the case. A schedule can need finer steps to
pass replay, and each hydraulic system then keeps its own. The bound is therefore
compared with the income of the same controls on the steps of the case,
`bound.value_on_case_steps`. It differs from `bound.feasible_value`, the income of
the schedule on its own steps, by the error of the coarser steps. This value is
`None` if the controls miss a limit on the steps of the case. The gap then uses
`feasible_value`, and finer steps can account for part of it.

The search stops by the income of the schedule on its own steps. Ask for a gap no
smaller than the error of the time steps, or the final comparison can miss it.

One search tree decides unit states, listed gate positions and river
operating states, and dispatches each plan it finds. An existing plan sets
the value to exceed. Adjustable gates need no decision of their own: the
search chooses their discharge, and the opening follows from the discharge
and the levels. Dispatch then optimizes the opening held in each interval.

The upper bound covers all permitted commitments, whichever plans were tried. A
failure to find a plan within the allowance does not establish infeasibility.

The gap is numerical and applies only to the time steps of the case.
A loose upper bound alone says little about actual lost revenue.
The [benchmark notes](solver-experiments.md) show how to run a cold
check and how to check a saved schedule.

## Update, continue and save a problem

Reuse the same problem after input changes or execution of a schedule:

```rust,ignore
let mut problem = SchedulingProblem::new(&case)?;
let first = problem.solve(&options)?;
problem.advance(executed_through)?;
problem.update(|inputs| inputs.prices = new_prices)?;
let next = problem.solve(&options)?;

let checkpoint = serde_json::to_vec(&problem)?;
let mut restored: SchedulingProblem<'static> = serde_json::from_slice(&checkpoint)?;
let next = restored.solve(&options)?;
```

A rejected update leaves the previous problem intact. Compatible control axes
retain the previous start. `problem.schedule()` returns the latest verified
schedule for the current inputs; `set_schedule` imports a plan after
reconstruction and replay. `start_from` only suggests controls for the next solve, such as
those that `controls.for_case(&old_case, &new_case, shift)` takes from another horizon.

Serde saves inputs, executed history, controls and time partitions, not a live solver
session. Use durable application storage.

Advance at an interior operating boundary. The elapsed prefix becomes storage,
release, unit and gate history. Times remain absolute. A limit over a period that
has begun keeps its value and price, and the executed part counts through the
histories. Periods that have ended are dropped. A change of storage or level over a
period cannot continue after a restart within it. `problem.carry_out(&schedule, time)`
gives the same histories, also at the end of the horizon, where a new grid can follow.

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

Pressure-connected reservoirs, junctions, tunnels, level-difference channels
and fixed-speed pumps share a partition. Held adjustable discharges do not
couple instantaneous pressure equations. River feedback cycles share a
partition, and machine energy uses the intersections of its endpoint cells.
Automatic refinement operates on these local partitions; all water volumes
and operating decisions remain coupled in one nonlinear optimization.

## Storage curves

Use `StorageCurve::Polynomial { reference_volume, elevation, slope, curvature }`
or `StorageCurve::Table(TableCurve::new(x, y)?)`. Measured levels must be
finite, ordered, nondecreasing and cover the allowed volume range; there is no
fitting or smoothing.

`level(volume)`, `mean_level(before, after)` and `potential(volume)` evaluate
the relationship. The integral mean preserves storage work, including equal
endpoint volumes and crossed table knots. Potential has units m⁴ (multiply its
change by water density and gravity for joules). Public table lookups reject
coordinates outside the measured range; solver trials may use end-secant
continuation without relaxing physical bounds.

## Turbine curves

Use `Efficiency::constant(value)`, `Efficiency::Quadratic { ... }`, or
`Efficiency::Table(TurbineTable::new(heads, curves, flow, options)?)`.
`heads` are ordered net hydraulic heads in metres; each has its own original
`TableCurve` of discharge (m³/s) against hydraulic efficiency, and a `Bounds`
record giving its on-state discharge envelope. The curves may use different
discharge grids. The envelope is independent of the efficiency knots and adds
to the unit's static discharge limits.

```rust,no_run
use openshop::{Bounds, DischargeInterpolation, TableCurve, TurbineOptions, TurbineTable};
let table = TurbineTable::new(
    vec![80.0, 120.0],
    vec![
        TableCurve::new(vec![5.0, 12.0, 20.0], vec![0.82, 0.91, 0.87])?,
        TableCurve::new(vec![5.0, 9.0, 15.0, 20.0], vec![0.83, 0.90, 0.93, 0.89])?,
    ],
    vec![Bounds::new(5.0, 15.0), Bounds::new(5.0, 20.0)],
    TurbineOptions { interpolation: DischargeInterpolation::Pchip, ..Default::default() },
)?;
# Ok::<(), openshop::Error>(())
```

Interpolation in discharge is linear or shape-preserving cubic Hermite (PCHIP),
(see the paper for the interpolation method). Each curve is interpolated independently; the
result and the discharge envelope are linear in head. No new knots are fitted.
`table.efficiency(q, h)?` and `table.flow_limits(h)?` evaluate the declared model.
Power always uses the actual net hydraulic head, including penstock loss.

By default the data must cover the complete unit operating range. Explicit
`Extrapolation::Linear` permits end-secant continuation in head or discharge.
Discharge continuation uses the end secants even for PCHIP. A single reference
head requires `head_extrapolation: Extrapolation::Constant`, declaring efficiency
and the envelope independent of head. It does not make power independent of head.
Preparation checks that the interpolation policies define the response. The
nonlinear model enforces the head-dependent discharge envelope and hydraulic
efficiency between `minimum_efficiency` and one. These constraints may exclude
part of the unit's declared head range; an infeasible head slice does not invalidate
an otherwise usable turbine. Values are neither clipped nor silently repaired.

Generating units may declare a head range that includes negative values. A
committed unit can then idle with zero flow and power at negative head. Positive
discharge still requires nonnegative hydraulic work, `Q H ≥ 0`, independently of
efficiency; zero efficiency cannot permit uphill transfer. Pumps require a
strictly positive declared lift. Public power evaluation rejects negative
discharge and negative hydraulic work.

## Plants and pumping

A `Plant::new(name, source, target)` groups units with common hydraulic
endpoints. A [limit](#limits) that names a plant applies to the sum over its units.
The plant runs while any member runs, and its `switching` sets the least times in each
state and the [costs of starting and stopping](#starting-and-stopping).

The machines of a plant discharge into its target. If the water first passes
something on its way there, give the plant an `outlet`: a [passage](#passages)
whose elements are listed from the machines to the target. All units share it.
The machines set the flow, so an outlet has no gate, and the level behind them
follows from the total discharge and the level of the target.

```rust
use openshop::{Element, Error, Passage, Plant, Section, TableCurve};

fn outlets() -> Result<[Plant; 3], Error> {
    let station = |outlet| Plant {
        outlet: Some(Passage::new(outlet)),
        ..Plant::new("Station", "Lake", "Fjord")
    };
    // The machines never meet a level below 12 m.
    let sill = vec![Element::Sill { level: 12. }];
    // A tailrace known by its head loss (m) at each total discharge (m³/s).
    let loss = TableCurve::new(vec![0., 40., 80.], vec![0., 0.3, 1.2])?;
    let tailrace = vec![Element::measured_loss(loss)];
    // A partly filled tunnel, 300 m long, that ends above the fjord.
    let section = Section::rectangle(6., 7.)?;
    let tunnel = vec![
        Element::reach(10., section.clone(), 300., 35.),
        Element::opening(10., section),
    ];
    Ok([station(sill), station(tailrace), station(tunnel)])
}
```

When a measured loss also depends on the water level, use
`Element::MeasuredLoss` with one curve per level. Curves must cover the
discharge of all units together. The outlet counts once per plant, also for
reserve activation at the scheduled heads. Plant endpoints follow the water, so
the outlet of a pumping plant leads to its upper reservoir. For distinct
penstocks with a shared tailrace, use separate plants and a pressure junction at
the outlet; model the shared loss once, not again in the outlets.

Set `unit.mode = UnitMode::Pump` for pumping; endpoints follow water motion.
Power is a positive magnitude in both modes; the objective subtracts pumping
consumption. `CommitmentExclusion` permits
at most one named group to run, while allowing parallel units within that group.

A variable-flow pump uses the ordinary efficiency curve. A fixed-speed pump
uses `PumpCharacteristic::new(heads, discharge, efficiency, head_extrapolation)`;
its discharge follows head when on. A single head requires
`Extrapolation::Constant`.

`electrical_efficiency` is the efficiency of the generator or motor, η(P), as a
function of its electrical power P in MW. It is a constant (`0.97`, by default 1)
or a `TableCurve`:

| Mode | Balance |
| --- | --- |
| Generate | `P = η(P) · 0.00981 Q H η_turbine` |
| Pump | `P η(P) η_pump = 0.00981 Q H` |

A curve must cover the power range `[power.min, power.max]` of the running unit
and give increasing shaft power there. It need not reach zero, because a stopped
unit has exactly zero power.

## Starting and stopping

A unit either runs within its range of flow and power, or stands still. A plant runs
while any of its units runs. A river with a `minimum_flow` carries at least that flow
or is dry. All three have the same `switching`:

| Field | Meaning |
| --- | --- |
| `minimum_up_time`, `minimum_down_time` | Least hours in each state |
| `startup_cost`, `shutdown_cost` | Cost of each start and stop, which may change over time |

```rust
use openshop::{HydroSystem, Series, Switching};

fn switching(system: &mut HydroSystem) {
    system.units[0].switching.startup_cost = 100.0.into();
    // Charged once for the first unit of the plant, and dearer at night.
    system.plants[0].switching.startup_cost =
        Series::steps(vec![0., 6., 22.], vec![400., 250., 400.]);
    system.rivers[0].minimum_flow = 4.;
    system.rivers[0].switching = Switching {
        minimum_up_time: 6.,
        minimum_down_time: 12.,
        ..Default::default()
    };
}
```

A minimum time may extend beyond the horizon; it is not necessary to finish every run
before the end. The [history](#before-the-start) gives the state before the start. A
unit without a history has just been stopped, and a river without one was dry.
A limit on `Quantity::running(name)` prescribes a state. Natural inflow and water from
upstream count in the flow of a river, so a dry state cannot erase them.

`Unit::minimum_efficiency` restricts the machine's actual hydraulic efficiency;
it does not replace low curve values with a floor. The same restriction applies
to generating, variable-speed pumping and fixed-speed characteristics.

## Before the start

A `History` gives the course of a quantity before the start of the horizon, on
consecutive intervals in the absolute hours of the operating grid. It ends at
the start. An empty history knows nothing.

```json
"history": {"times": [-6, -1, 0], "values": [8, [8, 6]]}
```

Here a flow was 8 m³/s for five hours and then fell to 6 m³/s along a straight
line. In general, the numbers for an interval are the coefficients of a
polynomial in the Bernstein basis, which is how a restart records dispersed
river flow. In Rust, use `History::steps(times, values)` for constant values and
`History::line(times, &values)` for values joined by straight lines.

| Field | Quantity | Used for |
| --- | --- | --- |
| `unit.history.on` | 1 running, 0 stopped | minimum times, start costs |
| `unit.history.flow`, `.power` | m³/s, MW | the first change, earlier periods |
| `river.history` | release, m³/s | water on its way, the first change, earlier periods |
| `reservoir.history` | storage, m³ | range of the level |
| `gate.history` | gate opening | closure waits, adjustment cost |
| `limit.history` | flow of the limit, m³/s | tunnels and arrivals in earlier periods |

The past of a plant is the sum over its units; it ran while any unit ran.
Without a history of `on`, a unit ran while it passed water. The past may
violate new limits.

Limits on changes compare the first interval with the mean over the interval
before the start. That interval is as long as the first one, unless
`ScheduleCase::previous_interval_hours` states its length. If less is known, the
known part counts. If nothing is known, the first change is free. A restart sets
the length and extends the histories.

## Values over time

Prices, inflows, boundary levels, gate openings, bounds, costs and reserve
requirements can all change over time. Each is a `Series`: one number, or values
that hold from their times on.

```rust
use openshop::{Boundary, ScheduleCase, Series};

fn forecast(case: &mut ScheduleCase) {
    // Currency/MWh, from hour 0, 6 and 22.
    case.prices = Series::steps(vec![0., 6., 22.], vec![35., 60., 40.]);
    // One inflow in m³/s for each interval of the grid.
    let rates = case.grid.windows(2).map(|w| if w[0] < 12. { 8. } else { 5. });
    case.system.reservoirs[0].inflow = Series::on_grid(&case.grid, rates.collect());
    // The level of the sea in m.
    case.system.boundaries.push(Boundary {
        name: "Sea".into(),
        head: Series::steps(vec![0., 6., 12., 18.], vec![0.6, -0.4, 0.7, -0.5]),
    });
}
```

```json
"prices": {"times": [0, 6, 22], "values": [35, 60, 40]},
"boundaries": [{"name": "Sea", "head": 0.6}]
```

Times are absolute hours. The last value holds from then on, so a forecast may be
longer than the horizon, and one that begins earlier needs no change at a restart. A
series has no value before its first time; only limits may begin after the start.
The operating grid must contain every change within the horizon. `at(time)` returns
the value from a time on.

## Limits

`ScheduleCase::limits` holds every restriction on operation, and every price of
exceeding one. All have the same form: a quantity, observed in windows of time,
lies between a minimum and a maximum.

```rust
use openshop::{Limit, LimitValue, Measure, Quantity, Series, Window};

fn limits() -> Vec<Limit> {
    vec![
        // The river receives at least 4 m³/s, and 6 m³/s from hour 12.
        Limit::new("Environmental flow", Quantity::flow("Bypass"))
            .min(Series::steps(vec![0., 12.], vec![4., 6.])),
        // The station changes by at most 20 MW per hour.
        Limit::new("Ramp", Quantity::power("Station"))
            .measure(Measure::Rate)
            .min(-20.)
            .max(20.),
        // Mean power over a day. Each missing MWh costs 80.
        Limit::new("Delivery", Quantity::power("Station"))
            .between(0., 24.)
            .min(LimitValue::priced(50., 80.)),
        // Up to 20 000 m³ may be missing at hour 24, at 0.02 per m³.
        Limit::new("Final storage", Quantity::storage("Lake"))
            .at(24.)
            .min(LimitValue::priced(3e6, 0.02).within(2e4)),
        // The lake never varies by more than 0.5 m in a day.
        Limit::new("Level range", Quantity::level("Lake"))
            .measure(Measure::Range)
            .window(Window::Periods(vec![0., 24., 48.]))
            .max(0.5),
        // The unit is out for maintenance until hour 6.
        Limit::new("Maintenance", Quantity::running("Unit 1"))
            .max(Series::steps(vec![0., 6.], vec![0., 1.])),
    ]
}
```

The same in JSON:

```json
"limits": [
  {"name": "Environmental flow", "quantity": {"flow": {"through": ["Bypass"]}},
   "min": {"times": [0, 12], "values": [4, 6]}},
  {"name": "Ramp", "quantity": {"power": ["Station"]}, "measure": "rate",
   "min": -20, "max": 20},
  {"name": "Delivery", "quantity": {"power": ["Station"]}, "window": {"periods": [0, 24]},
   "min": {"value": 50, "price": 80}},
  {"name": "Final storage", "quantity": {"storage": "Lake"}, "window": {"at": 24},
   "min": {"value": 3e6, "price": 0.02, "allowance": 2e4}}
]
```

### Quantities

| Quantity | Unit | Meaning |
| --- | --- | --- |
| `flow`, `flows` | m³/s | Sum of flows through units, plants, tunnels and into rivers. A tunnel's flow has a sign |
| `arrival` | m³/s | Flow out of the lower end of a river |
| `power` | MW | Sum over units and plants. Pumps count as positive |
| `storage`, `level` | m³, m | Of a reservoir. `level` is also the head at a [junction](#junctions), at every moment |
| `head(from, to)` | m | Level of one reservoir or boundary above another |
| `opening` | 0 to 1 | Gate of a tunnel |
| `OpenGates` | number | Tunnels with an open gate, also when no water flows |
| `running` | 0 or 1 | State of a unit, a plant or a river with a `minimum_flow` |

`Quantity::Flow { through, arriving, inflow }` sums flows of both kinds and adds a
known `inflow`, for example at a gauge below several outlets. A limit names each
object once, and either a plant or its units. Only one unit, plant, tunnel or river may
have the name, except that a plant may share it with its only unit.

### Windows and measures

| Window | Observed |
| --- | --- |
| `Always` | At every moment. For flow, only that of one object |
| `Intervals` | Mean, or change, in each operating interval |
| `Periods(times)` | Between consecutive times; also `between(start, end)` |
| `Rolling(hours)` | In every window of this length |
| `At(time)` | At one time |

Without a window, storage, levels and openings are limited at every moment, and
other quantities in each operating interval. For power the difference matters:
the head falls while a unit runs, so its power exceeds the mean at first. For the
same reason, prescribe power by its mean: no constant discharge keeps it equal to one
value at every moment while the head changes.

| Measure | Taken in each window |
| --- | --- |
| `Value` | The value, or its mean |
| `Rate` | Change per hour. `min` is negative and limits a fall |
| `Change` | The mean less that of the window before. With `Rolling`, the mean in the interval that follows less the mean over the window. For storage and level, the end less the beginning |
| `Range` | Greatest less least level |

A volume is a mean flow over a period: at most 86 400 m³ in a day is a mean of
1 m³/s. Rates of flow and power are taken between the middles of two intervals.
The power of a single unit or plant may in addition change by the minimum power at
a start or stop. Discharge and sums of several objects have no such allowance.

A period may begin before the start if the past is known. Units, plants and rivers
have [histories](#before-the-start). For tunnels and arrivals, state the past flow
in the `history` of the limit; if it is given, it replaces all others. A period
whose past is unknown is an error. Periods of flow need not follow the operating
grid, but must end within the horizon. The range of a level may be limited over a
period that ends later; the part inside the horizon then counts. A period that ended
before the start no longer counts, and one that begins after the end is an error.

A rolling mean is checked whenever one of its edges passes a change of the flow,
where a mean of held flows has its extrema. If travel times disperse the arrivals,
the mean can be slightly greater between these times.

### Changes and conditions

A limit whose bound is a [`Series`](#values-over-time) begins at its first time. If
the bound changes within a window, its mean over the window counts. For a `Range`,
the bound at the beginning of the period counts, unless it pauses within it. To limit
the first change, the bound needs a value before the start.

A bound can also pause. Where a maximum is `f64::INFINITY`, or a minimum
`f64::NEG_INFINITY`, nothing is limited, nor in any window that includes such a time.
JSON writes both as `null`. A window that begins before the start still needs the
earlier values, since its mean is reported:

```json
"max": {"times": [0, 6, 18], "values": [20, null, 20]}
```

A known plan is a limit too. This one keeps a unit running until hour 6 and stopped
from then on. `solve` optimizes the flows and all states that remain free:

```rust
use openshop::{Limit, Quantity, Series};

fn plan() -> Limit {
    Limit::new("Plan", Quantity::running("Unit 1"))
        .equal(Series::steps(vec![0., 6.], vec![1., 0.]))
}
```

`while_running(name)` applies a limit only while a unit or plant runs. A minimum
without it forces the unit to run. `when_starting(unit)` applies to a head
difference at the moments when the unit starts:

```rust
use openshop::{Limit, Quantity};

fn heads() -> [Limit; 2] {
    let head = || Quantity::head("Lake", "Fjord");
    [
        Limit::new("Running head", head()).min(118.).while_running("Unit 1"),
        Limit::new("Starting head", head()).min(120.).when_starting("Unit 1"),
    ]
}
```

These are differences between water levels, before losses in tunnels and machines.
A pump lifts water, so its head runs from the upper level to the lower one.

### Prices

A limit without a price must be met. With one, a deviation costs its price:

| Quantity | Price per |
| --- | --- |
| Flow | m³ that passes outside the limit |
| Power | MWh |
| Storage, level | m³, m |
| Change | unit of the quantity, once per change |

Without an `allowance`, any deviation can be bought. The physical ranges of
reservoirs, machines and rivers always hold. Two common costs need no other form:

```rust
use openshop::{Limit, LimitValue, Measure, Quantity};

fn costs() -> [Limit; 2] {
    [
        // Every m³ released costs 0.002.
        Limit::new("Use", Quantity::flow("Bypass")).max(LimitValue::priced(0., 0.002)),
        // Every change of the release by 1 m³/s costs 7.
        Limit::new("Change", Quantity::flow("Bypass"))
            .measure(Measure::Change)
            .equal(LimitValue::priced(0., 7.)),
    ]
}
```

Prices apply to values and changes in intervals, in periods or at a time. A price
that is a `Series` must have a value throughout each window that it applies to.

### Results

`schedule.limits` gives an outcome for each limit in input order: its `windows`, the
`values` in them, the `deviations` (negative below a minimum) and the `cost`, which
the objective already includes. A limit without bounds only reports its values.
Limits at every moment, on a head, a range, an opening or a state report no windows.
Deviations are computed from the reconstructed flows, not copied from the solver.

A limit that cannot be imposed, such as a price on a state, is an input error.

## Tunnels

`Tunnel::new(name, source, target, capacity, passage)` connects two nodes through a
[passage](#passages), the elements that the water passes. One element may stand for
the whole passage. A tunnel that always runs full has one known loss:

```rust
use openshop::{Element, Gate, Passage, Tunnel};

fn tunnels() -> [Tunnel; 3] {
    // Loses 0.015 Q|Q| metres at the signed discharge Q.
    let main = Tunnel::new("Main", "Lake", "Intake", 35., Element::loss(0.015));
    // The gate raises the loss factor to 0.05 / opening.
    let mut side = Tunnel::new("Side", "Lake", "Intake", 15., Element::loss_gate(0.05));
    side.gate = Some(Gate::between(0.1, 1.).or_shut());
    // No element: the same head at both ends.
    let ideal = Tunnel::new("Link", "Intake", "Shaft", 50., Passage::default());
    [main, side, ideal]
}
```

In JSON: `"passage": [{"kind": "loss", "factor": 0.015}]`, with `"movable": true` for
the gate, and `"passage": []` for an ideal link.

The opening of a [gate](#gates) lies in [0,1]. It is not actuator travel, area
or an inferred gate height. A closed gate imposes zero flow, not equal heads.

An ideal link equates the end heads when open, and conservation at a pressure junction
sets its signed flow, still bounded by `capacity`. Ideal links must connect through
pressure junctions: each
connected group of ideal links must be a tree with at most one reservoir or
boundary. A loop or a path between two fixed heads has an undetermined flow
split and is rejected; contract such nodes, or give a link resistance.

## Gates

`Tunnel::gate` states where a gate can stand. Without one, the tunnel is fully
open.

```rust
use openshop::{Gate, History, Limit, Quantity, Series, Tunnel};

fn gates(tunnel: &mut Tunnel) -> Limit {
    // One of three positions; anywhere in a range, or shut; or always half open.
    tunnel.gate = Some(Gate::positions([0., 0.5, 1.]));
    tunnel.gate = Some(Gate::fixed(0.5));
    let mut gate = Gate::between(0.2, 1.).or_shut();
    // It was shut in the day before the start. Moving it all the way costs 10.
    gate.history = History::steps(vec![-24., 0.], vec![0.]);
    gate.adjustment_cost = 10.;
    tunnel.gate = Some(gate);
    // The gate follows a plan from the start, and another one from 12 h.
    Limit::new("Gate plan", Quantity::opening(&tunnel.name))
        .equal(Series::steps(vec![0., 12.], vec![0., 0.6]))
}
```

In JSON the openings are numbers and ranges in increasing order:
`"gate": {"openings": [0, {"min": 0.2, "max": 1}], "adjustment_cost": 10}`.

The opening is held over each operating interval. A shut gate has zero flow and no
pressure equation, so a range starts above 0 and the shut gate is listed apart from
it. Only where water [falls into a river](#water-that-falls-into-a-river) may a range
reach 0, unless closures or open gates are counted. If the opening before the start
is unknown, the first movement is free and does not count as a closure.

Capacity bounds discharge magnitude.

## Passages

A `Passage` describes a tunnel by what the water passes, in order from source to
target. The same law covers full, partly full and dry tunnels, gates, weirs and
orifices:

```rust
use openshop::{Element, Error, Passage, Section, Tunnel};

fn link() -> Result<Tunnel, Error> {
    let section = Section::rectangle(5., 5.)?;
    let passage = Passage::new(vec![
        // Floor in m, section, length in m, Strickler coefficient in m^(1/3)/s.
        Element::reach(100., section.clone(), 800., 35.),
        Element::gate(100., section.clone()),
        Element::reach(98., section, 1200., 35.),
    ]);
    // Half-open gate, supply at 104 m, receiving level at 101 m.
    println!("{} m³/s", passage.discharge(0.5, 104., 101.)?);
    Ok(Tunnel::new("Link", "Shallow", "Deep", 60., passage))
}
```

Each element has a conductance `G(h) ≥ 0` (m⁵/s²) that depends on the water level
`h` and passes `Q|Q| = ∫ G dh` between the levels on its two sides. No water passes
below the highest floor.

| Element | Conductance |
| --- | --- |
| `Element::reach` | `K²/L`: Strickler conveyance `K` of the wetted section over length `L` |
| `Element::reach_with_loss` | The same shape, scaled to a known loss factor R (s²/m⁵) of the full section |
| `Element::opening` | `2g (μA)²` for wetted area `A`; an orifice, an inlet or, with `Section::channel`, a weir |
| `Element::gate` | An opening whose upper edge stands at `opening` times the section height |
| `Element::Sill` | Infinite above its level: a crest without loss |
| `Element::loss` | `1/R` at every level, for a part that always flows full |
| `Element::loss_gate` | `opening/R` at every level |
| `Element::gate_with_loss` | `1/R` at every level, for a known loss factor R at each gate opening |
| `Element::Measured` | Tables of G by water level, one per gate opening |
| `Element::rating`, `Element::gate_with_rating` | `dR²/dh` of a measured free discharge R(h), for one or several openings |
| `Element::channel_with_flow`, `Element::MeasuredLoss` | Measured head loss by flow and by the level on one side |

The contraction `μ` is 2/3, from critical flow over a crest; set `contraction` in
`Element::Opening` to use a measured value. A `Section` tabulates width against
height above the floor and may have an `open_top`. `rectangle`, `circle` and
`channel` build common ones.

A passage has at most one element that the tunnel's `gate` moves. Without such an
element the tunnel can only be open (1) or shut (0).
For measured gate losses `ΔH = R(b, h) Q|Q|`, supply `G = 1/R`; a zero loss cannot
be represented. `G` may not fall as the level or the opening rises. Between data
points `√G` is linear, as the wetted area is.

A tunnel that is submerged between two inlets above the lake floors (SHOP's
`start_height`, `end_height` and inlet weir) consists of its loss and a crest at
each end. A lake drains to its crest and no further, and
water falls freely into a lake below the other one. SHOP applies the weir only
where water enters the tunnel; `Element::Sill` states an end without it:

```rust
use openshop::{Element, Error, Passage, Section};

fn between_inlets() -> Result<Passage, Error> {
    let crest = |floor| Ok::<_, Error>(Element::opening(floor, Section::channel(5.)?));
    Ok(Passage::new(vec![crest(96.)?, Element::loss(0.002), crest(94.)?]))
}
```

In JSON, `passage` is a list of elements:

```json
"passage": [
  {"kind": "reach", "floor": 100, "section": {"width": {"x": [0, 5], "y": [5, 5]}},
   "friction": {"strickler": {"length": 800, "coefficient": 35}}},
  {"kind": "opening", "floor": 100, "section": {"width": {"x": [0, 5], "y": [5, 5]}},
   "movable": true}
]
```

`solve` chooses commitments and gate positions, and `objective_bound`
holds for every level and opening. Expect a wider gap for a partly full passage
than for a full one, because its flow depends more strongly on the levels.
`inflow_values` prices water on both sides, also of a passage that is still dry.

From a starting plan, `refine` improves flows and the positions of a continuous
gate, also where the passage runs dry, fills or reverses. Fixed and listed
positions stay as planned. It can need many iterations while the levels of two
lakes meet, so set `time_limit` for long horizons.

Water stored in the passage is not modeled; include it in the
reservoir curves if it matters. See [model validity](model-validity.md) for the
accuracy of the law.

## Junctions

Where tunnels and plants meet without a reservoir, give their ends the same name,
such as `"Intake"` above. Any end that names no reservoir, boundary or river is a
junction: it stores no water, so its flows sum to zero. At least two tunnels or
plants must meet there, which also catches a misspelled name. `system.junctions()`
lists them. In `Schedule::head` they follow the reservoirs and precede the
boundaries.

The range of the head follows from the levels around the junction, the losses of
tunnels without a gate, and the greatest head of pumps. A limit on the level
narrows it, for example to keep the roof of a tunnel submerged:

```rust
use openshop::{Limit, Quantity};

fn submerged() -> Limit {
    Limit::new("Submerged", Quantity::level("Intake")).min(939.)
}
```

## Tunnel outfalls

Setting `discharge_river` sends the water of a tunnel into that reach while
`target` remains the pressure reference. Outfall flow is nonnegative in the
declared direction; reverse flow cannot become a negative river release.
The source loses water once, and the receiving reservoir gains it through the
reach's arrival response. River inventory accounts for the intervening water.
A closed outfall tunnel still disconnects pressure. Ordinary tunnels remain
bidirectional. A limit can name the tunnel or the arrivals from its river.

## Waits after closing a gate

A `ClosureWait` in `system.closure_waits` names tunnels, protected plants and a wait
in hours. Closing any of the tunnels requires every unit in the protected plants to
remain stopped throughout that wait. A later reopening does not cancel it. Changes
between two positive positions do not count as closures. A closure in a gate's
`history` can still hold the plants at the start. Their units must then have
been stopped since that closure.

## Water that falls into a river

A tunnel whose `target` is a river ends in the open: spillways, sluices and bottom
outlets. Water falls freely from the last element of its passage, so that element
needs a floor, and the flow depends only on the level at the source. Without a
[gate](#gates), as on a spillway, the passage is always open.

```rust
use openshop::{Element, Error, Gate, Section, TableCurve, Tunnel};

fn outlets() -> Result<[Tunnel; 2], Error> {
    // A bottom gate 2 m wide and 1.5 m high at 96 m.
    let gate = Element::gate(96., Section::rectangle(2., 1.5)?);
    let mut sluice = Tunnel::new("Sluice", "Lake", "Brook", 20., gate);
    sluice.gate = Some(Gate::between(0., 1.));
    // Measured spill, m³/s, by water level, m. The crest is at 104 m.
    let spill = TableCurve::new(vec![90., 104., 105.], vec![0., 0., 60.])?;
    let spillway = Tunnel::new("Spillway", "Lake", "Brook", 60., Element::rating(spill));
    Ok([sluice, spillway])
}
```

Both lead to the river `Brook`. Its own `source` names the point where it starts,
such as `"Below the dam"`. If the `source` is a reservoir, the river also draws a
commanded flow from it, in m³/s and held over each control interval:
`Controls::river_withdrawal`. Limits on `Quantity::flow` of the river restrict or
prescribe all water that enters it, with natural inflow; limits on the flow of a
tunnel concern that opening alone.

A weir is `Element::opening` with `Section::channel`; an orifice is an opening with a
small section. Use `Element::reach_with_loss` for a pipe with a known loss.

`Element::gate_with_rating(openings, discharge)` takes one table of free discharge
by water level for each opening. Tables may have different levels, but each must
cover the levels of the source. Discharge may not fall when the level or the
opening rises. It is linear between neighbouring openings. The table at opening 0
still applies when the gate is closed, for example if water flows over it.
If other elements precede the table, discharge must rise strictly with the level
once water passes, because the law then needs the level for a given flow.

For SHOP's `up_level_flow_curve` with one table per gate height, convert each height to
an opening between 0 and 1. If a higher gate lets less water pass, the highest gate
has opening 0. A single table that the gate scales in proportion becomes two tables,
with zero discharge at opening 0:

```json
"passage": [{"kind": "rating", "openings": [0, 1], "discharge": [
  {"x": [100, 110], "y": [0, 0]}, {"x": [100, 110], "y": [0, 80]}
]}]
```

If water below the opening can rise and hinder the flow, let `target` name the
reservoir, junction or boundary that states its level, and set `discharge_river` if
the water enters a reach. A table of free discharge R(h) then also gives the flow
under water, `Q² = R(h_a)² − R(h_b)²`. It must start at zero and rise strictly, and
a wider opening may not lower the slope of R² at any level.

## Channels between reservoirs

A channel in which water can flow both ways is a tunnel with a passage. Where only
the flow at measured level differences is known, use
`Element::channel_with_flow(reference, levels, flow)`. Each table maps the source
level minus the target level (m) to the flow (m³/s), and applies at one water level
on the `reference` side:

```rust
use openshop::{Element, Error, ReferenceLevel, TableCurve, Tunnel};

fn channel() -> Result<Tunnel, Error> {
    let flow = [
        TableCurve::new(vec![-2., 0., 2.], vec![-30., 0., 30.])?,
        TableCurve::new(vec![-2., 0., 2.], vec![-50., 0., 50.])?,
    ];
    let element = Element::channel_with_flow(ReferenceLevel::Upstream, vec![100., 104.], &flow)?;
    Ok(Tunnel::new("Sound", "North", "South", 30., element))
}
```

Flow must rise with the level difference, be zero at zero difference, and be measured
up to the tunnel's capacity. The passage stores the inverse, the head loss by flow.
Between two water levels the loss is interpolated, and beyond them the nearest table
applies. Water passes at once, without a travel time.

## River travel times

`RiverTransport::Fixed { delay }` translates releases exactly in hours.
`RiverTransport::Distributed { curves }` uses `DelayCurve` records with
reference flow, ordered delay-bin edges and bin probabilities. Probabilities
must sum to one. One curve is independent of flow; several must cover zero
through capacity, with the response interpolated between reference flows.

Shared endpoint names define river junctions; outgoing reaches divide arrivals
by prescribed allocation fractions. River cycles require an intervening
reservoir. Junctions add and split arrival waves without averaging. Fixed
and flow-independent delays carry those waves through the next reach. A
flow-dependent reach projects a varying inlet wave to held rates before
applying its nonlinear release blend; it preserves jumps and integrates each
cell's volume. `transport_substeps` is the initial number of subdivisions per
operating interval for that local projection. It has no effect elsewhere.
Hydraulic replay refines time steps and, only where projection is used, the
transport subdivisions. River knots and storage extrema can be observed
without adding a pressure state or changing a control interval.

`arrival_volume` and `remaining_volume` evaluate transport in m³.
`problem.river_release_history(&schedule, "Reach")` returns represented
releases including history; its `arrival_rate(time, side)` and
`minimum_arrival(start, end)` give the arriving flow at a moment and its minimum.

For a separate calculation without averaging at river junctions, construct
held releases with `RiverWave::from_releases`. Route the result through each
reach with `routed(&transport)`, and merge or split waves with weighted
`RiverWave::sum`. Query `rate(time, side)` in m³/s or `volume(start, end)` in
m³. `window` can separate known releases before the horizon from computed
arrivals after it. This API supports fixed delays and distributed travel
with one flow-independent curve; it rejects flow-dependent curves. It
computes transport only: it does not check plant or river operating limits.

`river.history` holds past releases. A restart records dispersed releases as
polynomials, and routing uses them as they are. A reach whose delay depends on
flow needs constant past releases, because its blend was already evaluated on
held cells. This preserves water in transit across a restart without
re-averaging upstream waves.

## Spinning reserve capacity

Add a `ReserveGroup` to `case.reserve_groups` with named generating units,
upward and downward MW requirements, capacity prices and a response time in
hours. Optional maxima cap the MW offered by the group. An omitted
`shortfall_cost` makes both requirements hard. A positive coefficient prices
unserved MW over the duration of the operating interval.

For example, a single-unit group with a hard upward requirement can be
attached to a case as follows.

```rust
let mut spinning = openshop::ReserveGroup::new("Spinning", vec!["Unit".into()], 0.25);
spinning.up_requirement = 3.0.into();
spinning.up_price = 25.0.into();
case.reserve_groups.push(spinning);
```

Requirements, prices and maxima can change over time. A unit is eligible while its
`reserve.available` is 1, and not while it is 0. A positive activation
duration requires per-unit `reserve.up_energy` and `reserve.down_energy` budgets
in MWh. Allocations across groups share those budgets and the same power and
discharge headroom. The fastest group response at a plant determines the
available change in power and discharge over its response window.

A station's upward and downward operating points use the scheduled hydraulic
node heads, their own total discharge for shared tailwater, and the original
unit conversion laws. The unit stays on at both points. Three kinds of limits on one
unit or plant also hold for activation: on its power at every moment, on its discharge
in each interval, and on its rates of change. Other limits concern the plan alone.
This capacity model holds scheduled node heads fixed during
the response. It leaves activation routing and reservoir trajectories outside
the reserve calculation.

`schedule.reserves` reports allocations by group, eligible member and
operating interval. It also contains activated discharges by unit and
hydraulic cell, minimum unserved MW and the capacity revenue and cost.
`Controls::reserve_capacity` prescribes allocations for reconstruction.
[Reserve products](reserves.md) maps FCR-N, FCR-D, aFRR and mFRR onto groups.
Finer replay holds the allocation and recalculates the operating points at
the replayed heads. The reserve qualification budgets persist at restart.
