# OpenSHOP user guide

Storage and river inventory use m³; discharge m³/s; head and elevation metres;
time hours; power MW; electricity prices currency/MWh. Names identify
watercourse connections. Input collection order determines result row order.

## Solve a case

Construct a `ScheduleCase::new(system, grid, prices)`, add inflows and limits,
and prepare it once.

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
the bound is too loose. `Error::NoSolution` means a search ended without a
verified candidate, and `Error::Numerical` a singular or nonfinite evaluation.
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
`WarmStart`, `InitialPlan` (water plan), `Dispatch` and `Refinement`. A step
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

`problem.penalty_settings()` reports active and inactive targets, hard bounds,
the effective river release minima and penalty coefficients for each operating
interval, and the time factor for converting their deviations into a cost.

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
and bounds the objective on a common refinement of the supplied hydraulic
partitions. With a verified plan and finite variable bounds, PIQP first
prices the continuous relaxation of the linear master. OpenSHOP recomputes
an upper bound from those row prices, including the contribution from
any residual in the dual equations. SCIP can tighten this bound within
the remaining allowance. Model construction and individual solver calls can overrun the allowance.
`BoundScope::ScheduleUnitCommitment` fixes the supplied unit states; both scopes
enforce case prescriptions. The report gives the reconstructed value, best
available numerical upper bound, and absolute and relative gaps.
`coupled_upper_bound` is the nonlinear-pass bound when available.

The bound applies to that finite model, not another time grid or the
continuous-time problem. `improve_with_bound(&schedule, scope, &options)` also attempts local dispatch
from the global search's discrete decisions and keeps a verified improvement.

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
An error leaves the saved plan unchanged. Common-grid reconstruction, finer
replay, model construction and the solver share one allowance. The limit is
cooperative: model translation and native solver calls may finish after it.

Use `problem.bounded_report(&options, 0.05)?` to inspect the same search
without saving anything. Match on `report.outcome`.

- `BoundedOutcome::Verified(result)` includes the schedule and its case-wide
  bound, even when `result.bound.relative_gap` exceeds the requested target.
  Verification concerns the physical schedule. Check the gap separately.
- `BoundedOutcome::Unverified` gives the upper bound and its hydraulic grid
  and transport resolution. No schedule passed verification within the
  search, and the grid is that of the case. This does not prove infeasibility.

If an optional tightening pass times out before finding a finite dual bound,
the search retains its earlier upper bound on the same grid. A change in
hydraulic grid or transport resolution always requires a fresh bound.
Invalid inputs, failed solver calls and absence of any finite upper bound
still return errors. The report times start at the search, after case preparation.
`timings.first_verified` includes revalidation of an existing plan on a warm
start and is absent if no plan was verified. `timings.bounding` includes
model construction and any later bound tightening. `water_planning` measures
candidate construction and local replay for affine outfall networks.
`reconstruction` and `replay` measure common-grid preparation and verification,
and `dispatch` measures adaptive continuous recovery including its own checks.
Several plans are checked and dispatched at once beside the search, so these
three times are sums over plans and can exceed `timings.elapsed`.

The case-wide bound keeps all operating intervals. It rechecks an existing
plan on the common grid. For affine outfall networks the cold search first
looks for water plans with blocks of shared outfall commands. The solver chooses
these commands without historical targets, then releases the shared-command
constraints as time permits. Only plans that pass reconstruction and finer
replay can be used with a bound.

A bound holds only for the time steps on which it was computed, and a plan can
need finer steps than the case. Without a plan, the search therefore first finds
one verified schedule. Its time steps, divided further if its accuracy requires,
become the common grid for the search and the bound. If a better plan needs finer
steps still, the search continues from that plan on its steps.

One search tree decides unit states, listed gate positions and river
operating states, and dispatches each plan it finds. An existing plan sets
the value to exceed. Adjustable gates need no decision of their own: the
search chooses their discharge, and the opening follows from the discharge
and the levels. Dispatch then optimizes the opening held in each interval.

The upper bound covers all permitted commitments, whichever plans were tried. A
failure to find a plan within the allowance does not establish infeasibility.

The gap is numerical and applies only to the finite common grid.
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
reconstruction and replay. Serde saves inputs, executed history, controls and
time partitions, not a live solver session. Use durable application storage.

Advance at an interior operating boundary. The elapsed prefix becomes storage,
release, unit and gate history. Times remain absolute; previously counted
observation water is retained. Interval-average arrival windows and priced target
windows must not straddle the boundary.

`case.with_grid(refined_grid)` adds decision times without moving existing
boundaries or arrival windows. Map existing controls using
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
| `river_withdrawal[r]`, `river_opening[r]` | `.river_withdrawal(r)` |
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
endpoints. Flow/power bounds, ramps and minimum operating times apply to the
aggregate; the plant is on if any member is on.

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
consumption. `motor_efficiency` applies to pumps. `CommitmentExclusion` permits
at most one named group to run, while allowing parallel units within that group.

A variable-flow pump uses the ordinary efficiency curve. A fixed-speed pump
uses `PumpCharacteristic::new(heads, discharge, efficiency, head_extrapolation)`;
its discharge follows head when on. A single head requires
`Extrapolation::Constant`. The optional `generator_efficiency_curve` maps
electrical power to efficiency. It must cover the on-state range
`[power.min, power.max]` and give strictly increasing required shaft power
there; it need not reach zero. A stopped unit has exactly zero power and is
never looked up in the table. On a pump the same field is the motor
efficiency over electrical input (SHOP's pump `gen_eff_curve`): it replaces
`motor_efficiency` (which must then stay 1), must cover `[power.min,
power.max]`, and must make shaft power `P η(P)` strictly increasing. The pump
then satisfies `P η_motor(P) = 0.00981 Q H / η_pump`.

## Unit and plant operation

`UnitOperation` defaults to a unit that has just been stopped, with no minimum operating
times or ramps and zero transition costs. Set `minimum_up_time`
and `minimum_down_time` in hours. An obligation may extend
beyond the horizon; it is not necessary to finish every run before the end.

`flow_ramp.up/down` and `power_ramp.up/down` constrain changes in interval
means per hour, using the interval-midpoint spacing. Power ramps allow an
additional change of minimum power at startup or shutdown. Discharge ramps
have no such allowance. Plant restrictions apply to the aggregate. Transition
costs charge each start/stop once.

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
| `unit.operation.history.on` | 1 running, 0 stopped | minimum times, start costs |
| `unit.operation.history.flow`, `.power` | m³/s, MW | the first ramp |
| `river.history` | release, m³/s | water on its way, the first ramp |
| `reservoir.operation.history` | storage, m³ | level windows |
| `tunnel.opening_history` | gate opening | closure waits, adjustment cost |
| `flow_requirement.history` | observed flow, m³/s | windows that began earlier |

The past of a plant is the sum over its units; it ran while any unit ran.
Without a history of `on`, a unit ran while it passed water. The past may
violate new operating limits.

Limits on changes compare the first interval with the mean over the interval
before the start. That interval is as long as the first one, unless
`ScheduleCase::previous_interval_hours` states its length. If less is known, the
known part counts. If nothing is known, the first change is free. A restart sets
the length and extends the histories.

## Time-dependent operating inputs

`ScheduleCase::operations` holds `OperationalSeries` records. An explicit
`Object::Unit`, `Object::Plant`, `Object::Reservoir`, `Object::Tunnel` or
`Object::River` reference identifies its target. `Attribute` names the physical
quantity. Times are absolute hours, values are held until the next knot, and
static data apply before the first knot. The control grid must include every
operating change inside the horizon. Series may retain data outside the horizon.

Bounds can tighten the static domain; they cannot extend a physical curve's
domain. Unit/plant
inputs include production and discharge bounds/schedules, maintenance, forced
on/off states, costs and directional ramps. Reservoir inputs include inflows,
storage bounds and volume/level ramps. Tunnel openings and capacities, and river
inflows/capacities, can also vary in time. Continuous reservoir storage satisfies
both sides of a bound change at a scheduling vertex. Level ramps use actual
vertex levels, not interval mean levels.

A rate limit is integrated over the distance between observation midpoints.
If part of that interval is unrestricted, the comparison stays unrestricted.
The first comparison needs a supplied historical interval average. Plant flow
and power can inherit unit observations when their intervals match; explicit
aggregate observations use the plant's declared interval.

## Tunnel gates

Tunnel positions are normalized to [0,1]. They are not actuator travel, area,
or an inferred gate height. For signed discharge Q, the pressure loss is
`H_source − H_target = R Q |Q|`, with `R = loss_factor / opening` for an open
gate. A closed gate imposes zero flow, not equal heads. A [passage](#passages)
states other gate losses, and tunnels that can run partly full or dry.

`loss_factor` may be zero for an ideal connector. When open with zero total
resistance it equates the end heads, and conservation at a pressure junction
sets its signed flow, still bounded by `capacity` and observable through flow
requirements. Ideal links must connect through pressure junctions: each
connected group of ideal links must be a tree with at most one reservoir or
boundary. A loop or a path between two fixed heads has an undetermined flow
split and is rejected; contract such nodes, or give a link resistance.

Prescribe `opening` or supply discrete `gate_positions` for selectable gates.
Static and initial openings must be listed positions when choices are supplied.
An `Opening` series prescribes positions after its first knot. Without discrete
choices, prescribed positions may be continuous. `opening_history` supplies
the position before the start, by default `opening`, and `gate_adjustment_cost` prices absolute changes.

`continuous_opening: Some(Bounds::new(min, max))`, with `0 < min < max ≤ 1`,
makes the open position a continuous decision on `[min, max]` per control
interval, held over hydraulic steps (SHOP's `continuous_gate`). The position
is the same normalized opening that enters `loss_factor / opening` or moves the
gate of a passage. Set `gate_positions: vec![0.]` to also permit exact closure:
a closed gate has zero flow and no pressure equation; it is never represented
by a small positive opening. An `Opening` series may prescribe `0` (when
listed) or a position in the range. Reconstruction and replay use the chosen
position's resistance; interlocks count any positive position as open.
Capacity bounds discharge magnitude. Without a passage, both tunnel ends are
always submerged.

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
    Ok(Tunnel::with_passage("Link", "Shallow", "Deep", 60., passage))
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
| `Element::Loss` | `1/R` at every level, for a part that always flows full |
| `Element::gate_with_loss` | `1/R` at every level, for a known loss factor R at each gate opening |
| `Element::Measured` | Tables of G by water level, one per gate opening |
| `Element::rating`, `Element::gate_with_rating` | `dR²/dh` of a measured free discharge R(h), for one or several openings |
| `Element::channel_with_flow`, `Element::MeasuredLoss` | Measured head loss by flow and by the level on one side |

The contraction `μ` is 2/3, from critical flow over a crest; set `contraction` in
`Element::Opening` to use a measured value. A `Section` tabulates width against
height above the floor and may have an `open_top`. `rectangle`, `circle` and
`channel` build common ones.

A passage has at most one gate, driven by the tunnel's `opening`, listed positions,
continuous range or `Opening` series. Without a gate it is open (1) or shut (0).
For measured gate losses `ΔH = R(b, h) Q|Q|`, supply `G = 1/R`; a zero loss cannot
be represented. `G` may not fall as the level or the opening rises. Between data
points `√G` is linear, as the wetted area is.

A tunnel that is submerged between two inlets above the lake floors (SHOP's
`start_height`, `end_height` and inlet weir) consists of its loss and a crest at
each end. A lake drains to its crest and no further, and
water falls freely into a lake below the other one:

```rust
use openshop::{Element, Error, Passage, Section};

fn between_inlets() -> Result<Passage, Error> {
    let crest = |floor| Ok::<_, Error>(Element::opening(floor, Section::channel(5.)?));
    let loss = Element::Loss { factor: 0.002 };
    Ok(Passage::new(vec![crest(96.)?, loss, crest(94.)?]))
}
```

A passage replaces `loss_factor`, which must be zero. In JSON, `passage` is a list
of elements:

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

## Tunnel outfalls

`Tunnel::new(name, source, target, capacity, loss_factor)` constructs an open
pressure connection. Setting `discharge_river` sends its water into that reach
while `target` remains the pressure reference. Outfall flow is nonnegative in
the declared direction; reverse flow cannot become a negative river release.
The source loses water once, and the receiving reservoir gains it through the
reach's arrival response. River inventory accounts for the intervening water.
A closed outfall tunnel still disconnects pressure. Ordinary tunnels remain
bidirectional. Flow observations can refer to the tunnel or its downstream
river arrivals explicitly.

## Gate interlocks and closure waits

`TunnelInterlock::new(name, tunnels)` bounds how many listed gates have positive
positions. `min_open` and `max_open` apply even when flow is zero. Time-dependent
`MinOpen` and `MaxOpen` series use `Object::TunnelInterlock(name)` and must contain
integer counts.

A `ClosureWait` names a subgroup of tunnels, protected plants and a wait in
hours. Closing any member requires every unit in the
protected plants to remain stopped throughout that wait. A later reopening does
not cancel it. Changes between two positive positions do not count as closures.
A closure in a gate's `opening_history` can still hold the plants at the start.
Their units must then have been stopped since that closure.
Several groups express different closure obligations without direction-specific
special fields. These are operating restrictions, independent of flow direction.

## Reservoir outlets

A river that starts at a reservoir has a `passage` if its release depends on the
water level. Water falls freely from the last element into the reach, so that
element needs a floor. A river without a passage has a commanded release: the
opening times the capacity left by natural inflow.

`River::gate` and the series `GateMin` and `GateMax` bound the opening, which is
held over each control interval. A passage without a gate element, such as a
spillway, is always open. Natural inflow enters after the reservoir withdrawal and
is included in downstream routing and capacity checks.

```rust
use openshop::{Bounds, Element, Error, Passage, River, Section, TableCurve};

fn outlets(sluice: &mut River, spillway: &mut River) -> Result<(), Error> {
    // A bottom gate 2 m wide and 1.5 m high at 96 m.
    let section = Section::rectangle(2., 1.5)?;
    sluice.passage = Some(Passage::new(vec![Element::gate(96., section)]));
    sluice.gate = Bounds::new(0., 1.);
    // Measured spill, m³/s, by water level, m. The crest is at 104 m.
    let spill = TableCurve::new(vec![90., 104., 105.], vec![0., 0., 60.])?;
    spillway.passage = Some(Passage::new(vec![Element::rating(spill)]));
    Ok(())
}
```

A weir is `Element::opening` with `Section::channel`; an orifice is an opening with a
small section. Use `Element::reach_with_loss` for a pipe with a known loss.

`Element::gate_with_rating(openings, discharge)` takes one table of free discharge
by water level for each opening. Tables may have different levels, but each must
cover the levels of the reservoir. Discharge may not fall when the level or the
opening rises. It is linear between neighbouring openings. The table at opening 0
still applies when the gate is closed, for example if water flows over it.

For SHOP's `up_level_flow_curve` with one table per gate height, convert each height to
an opening between 0 and 1. If a higher gate lets less water pass, the highest gate
has opening 0. A single table that the gate scales in proportion becomes two tables,
with zero discharge at opening 0:

```json
"passage": [{"kind": "rating", "openings": [0, 1], "discharge": [
  {"x": [100, 110], "y": [0, 0]}, {"x": [100, 110], "y": [0, 80]}
]}]
```

If water below the outlet can rise and hinder the flow, use a `Tunnel` with this
passage and set `discharge_river` if the water enters a reach.

## Channels between reservoirs

A channel in which water can flow both ways is a tunnel with a passage. Where only
the flow at measured level differences is known, use
`Element::channel_with_flow(reference, levels, flow)`. Each table maps the source
level minus the target level (m) to the flow (m³/s), and applies at one water level
on the `reference` side:

```rust
use openshop::{Element, Error, Passage, ReferenceLevel, TableCurve, Tunnel};

fn channel() -> Result<Tunnel, Error> {
    let flow = [
        TableCurve::new(vec![-2., 0., 2.], vec![-30., 0., 30.])?,
        TableCurve::new(vec![-2., 0., 2.], vec![-50., 0., 50.])?,
    ];
    let element = Element::channel_with_flow(ReferenceLevel::Upstream, vec![100., 104.], &flow)?;
    Ok(Tunnel::with_passage("Sound", "North", "South", 30., Passage::new(vec![element])))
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
`minimum_arrival(start, end)` evaluate arrival windows and one-sided limits.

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

## River operation

`river.operation.flow_ramp` limits changes in upstream interval-average release
in (m³/s)/hour. The allowance is integrated between interval midpoints, including
unequal intervals and time-dependent `FlowRampUp`/`FlowRampDown` rates. The first
ramp starts from the mean release in `river.history`. These restrictions act
on the total upstream release, including natural inflow and arriving water at
river junctions. They also apply to signed level-difference channels.

`flow_change_cost`, or `Attribute::FlowChangeCost`, charges the absolute change
in successive interval-average releases. It is currency per m³/s of change,
charged once per change. It is not multiplied by interval duration.

`flow_cost`, or `Attribute::FlowCost`, is a linear usage cost on released water
in currency per (m³/s)·hour, as SHOP's `flow_cost_const`: an interval charges
`cost · release · hours`, that is `cost / 3600` per m³. It applies to the reach
entry flow, including natural inflow, and is not charged again at arrival.
Signed channels cannot carry it. `ObjectiveComponents::river_usage_cost` reports
it separately from change costs and release penalties.

Set `minimum_on_flow: Some(q)` when a directed reach must carry either zero
flow or at least `q` m³/s. The model uses the binary rows
`q_min y ≤ Q ≤ capacity y` on total interval-average release. A known previous
release must also be zero or in the on
range. Natural inflow and routed upstream arrivals remain in conservation;
an off state cannot erase that water. Signed level-difference channels do not
use this directed-flow disjunction.

`startup_cost` and `shutdown_cost`, including their operational series, charge
flow-state transitions. They require a positive `minimum_on_flow`, which makes
the two states distinct. SCIP proposes river states together with unit states
and tunnel positions, and search can change any of them. Continuous refinement
holds those states fixed. Independent validation checks the gap between zero
and the on minimum before accepting a schedule.

`river.operation.minimum_arrival` sets a downstream minimum in m³/s.
`Attribute::MinArrival` supplies changes at control boundaries, including an
explicit zero that disables the minimum. Historical releases contribute to
arrivals in the same way as scheduled releases.

`ArrivalPolicy::IntervalAverage` constrains the mean arrival over each control
interval. Supply `arrival_window_grid` to use other observation windows; their
edges must span the horizon but need not coincide with control boundaries.
Each window integrates the actual represented arrival wave. It does not
interpolate or redistribute control-interval arrival totals. A changing minimum
is averaged over the same observation window.

`ArrivalPolicy::Pointwise` enforces the instantaneous minimum throughout the
horizon. The wave is checked at its knots and stationary points between
knots, including both sides of a jump. The start uses its right limit and
the end its left limit. A changing minimum uses the matching side of its
own control boundary. Release capacities also inspect the inlet wave before
any local projection.


`Object::River(name)` also accepts `MinRelease`, a minimum upstream release in
m³/s averaged over a control interval. Natural inflow counts toward the minimum;
a reservoir supplies only the remaining withdrawal. At a river junction, the
bound applies to its interval-average outgoing release, including delayed water.
A positive `ReleasePenalty` prices the deficit in currency per m³. Zero or
omitted price makes `MinRelease` a hard minimum. A priced deficit is measured
on the original operating interval, independently of the hydraulic grid.
`Schedule.release_shortfall_volume` gives the missing volume and
`Schedule.release_penalty_cost` gives the total charge already deducted
from the objective.

## Hydraulic operating limits

`Unit::minimum_efficiency` restricts the machine's actual hydraulic efficiency;
it does not replace low curve values with a floor. The same restriction applies
to generating, variable-speed pumping and fixed-speed characteristics.

`gross_head_min` and `gross_head_max` constrain the surface-level difference
before machine and tunnel losses. `startup_gross_head_min` applies at an
off-to-on transition and uses the surface levels at that control edge. Running
limits use the represented interval mean levels. Pumping reverses the sign so
that its gross head is a positive lift. These limits also accept time-dependent
`GrossHeadMin`, `GrossHeadMax` and `StartupGrossHeadMin` series on units.

Plant endpoints supply the default gross-head references. If an endpoint is a
pressure junction, supply `Plant::gross_head_source` and/or `gross_head_target`
explicitly: gross-head references must be reservoir surfaces or fixed boundaries.
They may differ from machine head endpoints. Startup table levels are evaluated
at the actual starting storage, without smoothing or interpolating in time.

## Flow observations and water allowances

`FlowRequirement::new(name)` defines a sum of unit discharges, river releases,
river arrivals and signed tunnel flows. Add it to `ScheduleCase::flow_requirements`.
An observation introduces no water or hydraulic node. Local `inflow` augments
the observed rate only. River arrivals retain their control-interval average
meaning when a window cuts an interval.

`min_flow`/`max_flow` bound rates in m³/s. `min_volume`/`max_volume` bound the
horizon's integrated water in m³, including `initial_volume` carried from an
earlier schedule. `VolumeWindow` bounds water over its own absolute-hour window
and counts historical water exactly once. `RollingRamp` bounds the difference
from the preceding `hours`-long average, including both sides of a jump.
`PeriodRamp` compares time-weighted averages of consecutive, possibly unequal
periods. Ramp limits are differences in m³/s, rather than rates per hour.

Windows that began before the start need a `history` of the observed flow that
covers them. Windows are never shortened to fit available history. Active volume windows and period
ramps must finish within the horizon. `Object::FlowRequirement(name)` accepts
time-dependent `FlowMin`, `FlowMax` and `Inflow` inputs.

Preparation integrates interval overlaps into sparse linear equations. The same
rows constrain the commitment search and nonlinear dispatch. Results expose
`observed_flow` and `observed_volume` in requirement order; the latter includes
the previously counted water at its initial vertex.

## Reservoir level ranges

`ReservoirOperation::level_windows` contains `LevelWindow` records with absolute
start/end hours and a maximum level range in metres. Window endpoints inside
the horizon must be control vertices. A window ending after the horizon
constrains the known prefix; a window starting earlier requires past
storage in `ReservoirOperation::history`, which ends at the initial storage.

One unknown lower level bounds all surfaces in a window. The equations include
river-arrival vertices between control times, rather than checking control
endpoints alone. Physical reconstruction also checks the interior extrema of
the quadratic storage path for dispersed arrivals. Monotonicity of the
level–storage curve ensures these are the extrema of level as well.
Validation includes the historical extrema in the level range.
A zero range therefore enforces a constant surface without changing the curve.

## Priced operating targets

`ScheduleCase.soft_constraints` declares targets whose deviations have a price
and an explicit maximum. Reservoir storage or level is assessed at one control
vertex. Unit or plant power and discharge, and the observed flow of a named
`FlowRequirement` (`SoftTarget::ObservedFlow`, for example a tunnel minimum
flow with SHOP's `min_flow_penalty_cost`), are averaged over a specified window
whose endpoints must lie on the control grid. Observed-flow deviations are
priced per m³ like discharge. The requirement's own `min_flow` defaults to 0
and stays hard; set a negative `min_flow` for a tunnel that may reverse.
Unequal interval durations retain
their weights. A window crossing the scheduling horizon is rejected; an
assessment entirely outside the horizon is inactive.

For a lower target `L`, the equations are `value + slack >= L` and
`0 <= slack <= allowance`. An upper target uses `value - slack <= U`.
These inequalities apply only to the named target. Reservoir safety bounds,
machine operating ranges, conservation and pressure equations remain hard.
A zero allowance gives a hard target. A positive allowance requires an explicit
positive cost.

```rust
use openshop::{PenaltyLimit, SoftConstraint, SoftTarget};

case.soft_constraints.push(SoftConstraint {
    name: "Terminal storage".into(),
    target: SoftTarget::Storage { reservoir: "Lake".into(), time: 24.0 },
    lower: Some(PenaltyLimit {
        value: 3_000_000.0, // m³
        allowance: 20_000.0, // m³
        cost: 0.02, // currency/m³
    }),
    upper: None,
});
```

Storage costs are currency/m³, level costs currency/m, and power costs
currency/MWh. Discharge costs are currency/m³ of missing or excess water;
the average rate deviation is multiplied by the window duration in seconds.
Power targets use the positive generation or pumping magnitude, matching
`unit_power` and `plant_power`.

Returned `soft_slacks` contain the minimal physical shortfalls and excesses,
computed again from the returned schedule rather than copied from optimization
variables. `soft_penalty_cost` is their total cost and is subtracted from
`objective`. A permitted deviation is feasible; exceeding its allowance is not.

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
spinning.up_requirement = 3.0;
spinning.up_price = 25.0;
case.reserve_groups.push(spinning);
```

The group can change requirements, prices and maxima through time series on
`Object::ReserveGroup`. A unit's `reserve.available` flag and the
`ReserveAvailable` series control eligibility over time. A positive activation
duration requires per-unit `reserve.up_energy` and `reserve.down_energy` budgets
in MWh. Allocations across groups share those budgets and the same power and
discharge headroom. The fastest group response at a plant determines the
available change in power and discharge over its response window.

A station's upward and downward operating points use the scheduled hydraulic
node heads, their own total discharge for shared tailwater, and the original
unit conversion laws. The unit stays on at both points and obeys its
operating limits. This capacity model holds scheduled node heads fixed during
the response. It leaves activation routing and reservoir trajectories outside
the reserve calculation.

`schedule.reserves` reports allocations by group, eligible member and
operating interval. It also contains activated discharges by unit and
hydraulic cell, minimum unserved MW and the capacity revenue and cost.
`Controls::reserve_capacity` prescribes allocations for reconstruction.
[Reserve products](reserves.md) maps FCR-N, FCR-D, aFRR and mFRR onto groups.
Finer replay holds the allocation and recalculates the operating points at
the replayed heads. The reserve qualification budgets persist at restart.
