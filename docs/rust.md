# OpenSHOP user guide

Storage, cumulative release and river inventory are in **m³**. Flows use
m³/s, elevations and heads use metres, the time grid uses hours, power uses MW
and electricity prices use currency/MWh.

## Build and run

```sh
nix develop
cargo nextest run -p openshop
cargo run -p openshop --example schedule -- crates/openshop/examples/data/cascade.json 10
```

The example has two headwater stations, a pressure loop, rivers that merge and
split, and a downstream station with a 1000 m³ forebay. The final argument is the
optimization time allowance in seconds. Output is JSON in physical units.

Construct case data with `ScheduleCase::new(system, grid, prices)`, then add
inflows, prescribed commitments and operating targets through its public fields.
Prepare a
`SchedulingProblem::new(&case)`. Preparation validates data and resolves network
incidence and transport once. Call `problem.solve(&options)` to optimize; the
prepared problem can be reused for another solve. It borrows immutable inputs,
so Rust prevents the inputs changing while its numerical structure is in use.
Collection order determines result axes. Names identify connections.

`let physical = problem.reconstruct(&schedule.controls()?)?` independently solves
water balance, pressure losses, reservoir outlets and fixed-speed pump
characteristics from physical controls. It uses damped Newton iteration with
chunked automatic derivatives and a rank-revealing linear solve when necessary.
It does not invoke Ipopt or SCIP. `Controls.head_guess` optionally supplies finite
initial node heads through `HeadGuess { grid, head }`. Reservoir and boundary
heads still follow their physical data. These guesses matter when discharges do not determine all
intermediate pressures, for example between two turbines in series.
`Schedule::controls()` includes the optimized heads so reconstruction preserves
that pressure allocation. A head guess never replaces a pressure or conservation
equation. An initial guess is placed within junction head bounds; the solved
state can still violate an operating limit and is reported accordingly.

Reconstruction reports operating violations;
it never clips storage or discharge to hide an infeasible control schedule.
Reconstruction solves connected pressure systems on their own hydraulic intervals. At hydraulic
vertices, river-arrival changes, measured storage-curve crossings and
outlet-head floor crossings, it also
solves stationary pressure equations and checks instantaneous machine and tunnel
limits. Both sides of a control change use their own controls. Between successive
head observations, exact polynomial extrema check power, efficiency and discharge
over the whole head span. Refinement adds missing level-crossing
observations to optimization without shortening integration steps.
These finite observations do not bound every possible interior head excursion
or interior peak of total plant power.

Use `let (fine, error) = problem.validate_replay(&schedule, &TimeAccuracy::default())?`
to reconstruct the same operating decisions with smaller hydraulic steps and
finer transport quadrature. Check both `fine.validation.feasible` and `error.converged()`. The first
checks physical equations and restrictions; the second compares storage, levels,
cumulative river arrivals, water in transit and revenue between the two grids.
Storage and level-window extrema are checked between samples as well.
These differences estimate numerical convergence, without bounding continuous-time
error. Both `solve` and `refine` use this comparison to check their results.
`SolveOptions.time_accuracy` sets the comparison tolerances. When the error
is too large, the solver adds unresolved storage extrema to the affected local
partition, refines transport quadrature, or subdivides cells according to
storage, head, exchange-volume and energy differences in the finer replay.
Failed implicit steps also reduce the step size in their own pressure system.
The solver restores feasibility and checks the coupled trajectory again.
When the first feasible repair gives up revenue, dispatch also checks points
between the repaired controls and the higher-revenue starting controls. Each
point must pass hydraulic reconstruction and operating limits. This can
recover most of the revenue when a small violation near a binding limit
causes a large change in the initial repair.

`Schedule.time` records each physical quantity's own time edges; `Schedule.grid`
is the union of observation times, and `Schedule.operating_grid` retains the
original decision times. `Schedule.transport_substeps` records the transport
quadrature resolution per hydraulic step (one for exact fixed-delay routing). Adjustable discharge, gate
positions and commitments remain held over original intervals. Fixed-speed pump
flows follow their characteristics on each hydraulic step. Ramps, requested
average production, transition costs and operating targets retain their original
windows. Nonlinear generation is evaluated before taking time averages.

```rust,no_run
use openshop::{ScheduleCase, SchedulingProblem, SolveOptions};
fn optimize(case: &ScheduleCase) -> Result<(), openshop::Error> {
let mut problem = SchedulingProblem::new(case)?;
let schedule = problem.solve(&SolveOptions::default())?;
if schedule.validation.feasible {
    println!("Revenue: {}", schedule.objective);
}
    Ok(())
}
```

Use `problem.refine(&controls, &options)` to improve continuous dispatch with
unit commitments, river flow states and selectable tunnel positions held fixed. It first reconstructs
the supplied controls and retains a feasible starting schedule if optimization
fails or decreases its revenue. `problem.solve(&options)` remains the complete
commitment-search entry point. Both use the same nonlinear dispatch equations.

The nonlinear solver uses exact sparse first derivatives and a limited-memory
BFGS approximation to curvature. Local second derivatives remain available for
mathematical checks. At an iteration or time limit, the solver retains its best
point satisfying the original nonlinear constraints. During feasibility
restoration, a periodic physical reconstruction can stop the search early
when the controls already produce a valid trajectory. Revenue refinement
still uses the nonlinear solver's ordinary stopping criteria. Solver settings are
set by the library, without reading a working-directory `ipopt.opt` file.

`crates/openshop/examples/reservoir.rs` constructs and solves a case entirely
in Rust. The `schedule` example reads JSON at the application boundary; JSON
parsing stays in the example; `serde_json` is only a direct development dependency
of OpenSHOP. Serialization derives on data structs do
not perform I/O. The Rust API is a primary interface, not an implementation
detail behind a Python client. Python development is out of scope.

The development shell pins Rust, rust-analyzer, Clippy, nextest, Ipopt and SCIP.
Cargo uses incremental compilation and modest optimization in development.
`nix build .#openshop` separately builds and tests the release library with crane,
which caches dependencies independently of the package source. Native solver
libraries come from Nix. No nightly Rust compiler is needed.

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

## Objective bounds

`problem.objective_bound(&schedule, BoundScope::Case, seconds)?` reconstructs
the supplied controls on the common refinement of the schedule's hydraulic
partitions and its transport resolution, then uses SCIP to bound the objective
at that common resolution. This is not a bound for the different local-grid model. SCIP first solves a linear
relaxation with shared reservoir and junction heads. Conservation bounds the
volumes a reservoir can reach. Linear inequalities limit the pressure drop
along each tunnel and the power available to each unit. For measured turbines,
affine power bounds enclose whole interpolation cells. Both passes charge
priced targets and river operating costs. The linear pass encloses the
reservoir levels used in priced targets and uses actual gate limits to bound
withdrawals at head-independent river outlets. It propagates discharge bounds
downstream and encloses nonlinear river transfers on those narrower ranges.
With time remaining, SCIP adds the nonlinear pressure, storage, river and
conversion equations and can branch on continuous variable ranges.
Reserve activation uses the station tailwater and the same machine conversion
laws as nominal dispatch. A flow-dependent release uses one discharge variable
for all of its travel-time curves. Storage volumes at changes in river inflow
keep the nonlinear level equations sparse.

With `BoundScope::ScheduleUnitCommitment`, unit states are fixed to the
supplied schedule. Both scopes enforce case-level prescriptions. The report
includes the reconstructed value, the smallest available numerical upper
bound, and the absolute and relative gaps. `coupled_upper_bound` reports the
bound from the nonlinear pass when SCIP supplies one. The linear bound remains
available if the nonlinear pass runs out of time.

Use `problem.improve_with_bound(&schedule, scope, &options)?` to try
refining a schedule derived from either SCIP pass. OpenSHOP keeps an improvement
only after reconstruction on the bounded grids and finer replay. The returned
objective and bound concern the same finite interval model.

## Update, continue and save a problem

Use the same `SchedulingProblem` for the first solve and every subsequent
solve. Edit inputs with `update`. A valid edit replaces the prepared problem
and retains the previous controls when the grid and control axes still match.
The next `solve` reconstructs that starting point under the updated inputs.
When some of the schedule has been executed, call `advance` first to carry
forward storage, water in transit, and operating history.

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

Serialization saves the remaining inputs, history, and any saved controls,
local hydraulic partitions and transport subdivision count. Deserialization rebuilds the numerical problem and rechecks any
verified plan. Each solve starts a fresh solver session. Use
`problem.schedule()` to get the schedule eligible for
another advance. A solve can return an unverified trial. Check its validation
before using it. Applications can publish a checkpoint as one atomic write to
durable storage after changing the inputs, advancing, or solving.

Advance is defined at interior operating boundaries. Reconstruction on the
schedule's local hydraulic partitions and transport resolution supplies the executed reservoir states,
interval releases, operating histories and pending gate closure waits. The
continuation retains absolute
times and accounts for water already counted by flow observations. With
interval-average arrivals, restart at a boundary of every declared arrival
window. Pointwise arrivals allow any interior operating boundary. Both
policies require restarting outside the interior of any priced target window.
The continuation measures water value changes from the new initial state.

Use `case.with_grid(refined_grid)?` when decisions may change at additional
times. Every existing operating boundary stays on the grid. The refinement
holds the existing prices, inflows and prescribed states and keeps the
original arrival averaging windows. To reuse an older schedule as a starting
point, map its controls with `controls.on_grid(&old_grid, &new_grid)?`.
Hydraulic replay alone leaves the original decision times in place.

## Storage curves

Use `StorageCurve::Polynomial { reference_volume, elevation, slope, curvature }`
for an analytic relationship, or `StorageCurve::Table(TableCurve::new(x, y)?)`
for measured storage/elevation pairs. Storage coordinates are m³ and elevations
are metres. Tables retain the supplied knots and linear segments: there is no
fitting or smoothing. Input data must be finite, ordered, nondecreasing in level,
and cover the complete allowed reservoir volume range.

`curve.level(volume)?`, `curve.mean_level(before, after)?` and
`curve.potential(volume)?` evaluate the physical relationship. Table lookups reject
coordinates outside the measured domain. The integral mean is computed cell by
cell using weighted slopes; it does not divide by a zero volume change or subtract
nearby cubic potentials. The potential primitive is in m⁴; multiplying its change
by water density and gravity gives the potential-energy change in joules.

The nonlinear model uses one mean-head equation per interval for each nonconstant
polynomial or measured curve. The equation integrates each segment of the reservoir's piecewise-linear
storage interpolant, including changes caused by river arrivals.
Its first and second derivatives are assembled locally through the affine storage
paths. Sparse structure and chain-rule coefficients are prepared once, and numeric
callbacks reuse their buffers.
Each primary flow variable is scaled by its own unit or connection capacity;
a large river capacity does not determine the numerical scale of a small turbine.
A table constant over its operating range needs no head unknown.

The optimization objective expresses the change in stored-water value through
the water balances. A transfer between reservoirs therefore carries the
difference in their marginal water values. This is algebraically equal to
terminal minus initial inventory value, including water in transit, but removes
large cancelling storage terms from the numerical gradient. Reported revenue
is evaluated independently from terminal and initial inventories.

Trial points use end-secant continuation to let a solver recover from violated
constraints; storage bounds and the measured domain are still enforced and
validated. At knots, derivatives use the right segment except at the final knot.
These are piecewise derivatives: the table is not smoothed, and classical
second derivatives need not exist at a knot. Selected chain-rule identities are
checked in Lean; finite-difference tests also check the complete sparse Hessian.
Neither establishes a global optimality proof or verifies floating-point arithmetic.

`crates/openshop/examples/data/tabulated_cascade.json` uses synthetic storage and turbine tables with
pressure loops, delayed river splits/merges, commitment, power ramps and a 1000 m³
forebay. These numbers are synthetic, not field measurements:

```sh
cargo run -p openshop --example schedule -- crates/openshop/examples/data/tabulated_cascade.json 10
```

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
with weighted harmonic interior slopes following Fritsch and Butland (1984,
[DOI: 10.1137/0905021](https://doi.org/10.1137/0905021)). Each original curve is interpolated independently; the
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

Table units use net head and power unknowns with the physical equalities
`H = H_source − H_target − loss_factor Q²` and `P = 0.00981 Q H η(Q,H)`.
Their power limits are variable bounds and their power ramps are linear rows.
The local machine law supplies exact first and second derivatives using fixed-size
three-variable `num-dual` arithmetic; sparse chain-rule maps are prepared once. The head equality
retains the curvature of the upstream hydraulic equations. Off units have zero
flow and power and do not impose a turbine operating-head range. Trial evaluation
uses secant continuation to let a solver recover from violated constraints;
returned schedules must satisfy the declared physical domains.

Generating units may declare a head range that includes negative values. A
committed unit can then idle with zero flow and power at negative head. Positive
discharge still requires nonnegative hydraulic work, `Q H ≥ 0`, independently of
efficiency; zero efficiency cannot permit uphill transfer. Pumps require a
strictly positive declared lift. Public power evaluation rejects negative
discharge and negative hydraulic work.

## Unit operation

Each unit has a `UnitOperation` record. Its default has no minimum operating times
or ramps, zero transition costs, and an initially stopped unit. Supply
`minimum_up_time`, `minimum_down_time` and `initial_duration` in hours. Minimum
times are measured from control edges in physical time, including an obligation
remaining from the initial state. The final state may carry an obligation beyond
the modeled horizon; this is not a requirement to finish every run before the end.

`flow_ramp.up` and `.down` bound changes in interval-average discharge per hour.
They use the distance between interval midpoints, including unequal intervals.
`initial_interval_hours` is the duration of the historical observation. Supply `initial_flow` for a historical interval average; an observation for a
stopped unit must be zero. Without an observation, the first discharge ramp has
no historical reference and subsequent ramps still apply. Transition costs charge each start
and stop once. Prescribed commitments violating minimum times are rejected at
preparation.

`power_ramp.up` and `.down` similarly bound changes in generation, in MW/hour,
using the calculated nonlinear power. Starting permits an additional increase
of `power.min`; stopping permits the corresponding decrease. In symbols,
`P_t − P_prev ≤ up Δτ + P_min start` and
`P_prev − P_t ≤ down Δτ + P_min stop`, where `Δτ` is midpoint spacing.
Discharge ramps have no additional transition allowance. Supply `initial_power` for a historical average; omitting it leaves the first
power ramp without a historical reference. A supplied observation for a stopped
unit must be zero.
Historical flow and power need not lie in the new horizon's operating range;
the ramp equations determine whether the transition is possible. Plant-wide restrictions use the same operating equations on aggregate flow and
power.

## Numerical structure

`physics` contains scalar-generic constitutive equations used by both ordinary
evaluation and automatic derivative expressions. `model` defines physical inputs
and validates their domains. `river` prepares
conservative transport maps. `dispatch` assembles the nonlinear equations, while
`trajectory` evaluates physical states, revenue and residuals without invoking a
solver. `schedule` coordinates discrete proposals and nonlinear solves. Native
solver ownership, callbacks and mutable workspaces stay in their adapters.
File access and JSON conversion belong to the executable examples.

Preparation substitutes fixed variable values when checking affine constraints.
A satisfied constant row is omitted; a contradictory one remains infeasible.
This removes inequalities such as zero generation being at least zero at a
stopped plant. Such a tight constant row has no strict interior for the
nonlinear solver's barrier equations.

## Equations and current coverage

Reservoir storage obeys `V_next − V = 3600 Δt (inflow + incoming − outgoing)`.
The storage–elevation curve is quadratic or a measured piecewise-linear table.
Its exact integral mean remains well defined when the two volumes are equal. Constant
discharge through a unit produces `P = 0.00981 Q H η(Q,H)` MW, with quadratic or tabulated
efficiency and quadratic penstock losses. Unit commitment enforces either zero discharge
or the stated on-state discharge, head and power ranges. Startup costs and changes in stored and in-transit water value enter the revenue
objective. Initial inventory value is subtracted from the reported objective.

The commitment model bounds a separate power variable by the unit rating and
by the range of electrical power per unit discharge over admissible heads and
efficiencies. These bounds allow power and discharge setpoints to constrain
the same interval. The commitment objective takes the lower revenue estimate
from the reference conversion and the bounded power variable. Nonlinear
dispatch evaluates the physical power law at the chosen discharge and head.

Tunnel flow is signed. Open tunnels satisfy
`(H_source − H_target) opening = loss_factor Q |Q|` without a gate-loss curve.
`opening` is a head multiplier in this empirical law; it is not an area fraction.
With `gate_loss_factor_curve`, the law is
`H_source − H_target = (loss_factor + G(opening)) Q |Q|`.
The supplied table adds resistance in s²/m⁵, must cover positions [0,1], and must
have nonnegative finite values. Preparation evaluates the prescribed position
once; no gate-table lookup occurs in nonlinear callbacks.
Pressure validation reports the unscaled head error in metres, so a small opening
cannot hide a large hydraulic error. A closed tunnel has zero flow and imposes no pressure relation. Pressure
junctions conserve water without storage. Junction heads are independent
unknowns. Nonconstant reservoir mean heads and turbine net heads/powers have local
constitutive equations. All machines use the
same net-head and electrical-power unknowns with local work balances.

A fixed-delay river translates each release interval by its travel time.
At river junctions all arrival changes are retained, including historical
releases and plant outfalls. Outgoing reaches divide arrivals by prescribed
allocation fractions. Shared endpoint names define river junctions internally;
no additional public river-junction objects are needed. River cycles require an
intervening reservoir. River inventory includes water still in transit at the
end of the horizon, with its supplied terminal value.

Reservoir storage is piecewise linear between arrival changes. Interior states
are linear expressions of interval endpoints and incoming releases, so storage
bounds can be checked throughout an interval without adding storage variables.
Mean reservoir heads are integrated over those segments. This prevents an
arrival pulse from overflowing a small reservoir between control times.
Tunnel pressure equations use mean heads over each hydraulic step. Subdivision
keeps operating decisions fixed and resolves the pressure equations on the new grid.

Oximo builds the equations. The stable POUNCE expression evaluator supplies sparse
first and second derivatives directly in memory, including constraint curvature.
Measured storage means and turbine production supply local derivatives through
the same sparse nonlinear interface. Native Ipopt solves continuous dispatch. SCIP proposes on/off schedules using
linear generation estimates and the same water balances and river transport.
For a cold or physically infeasible start, dispatch first finds a feasible water
plan by minimizing duration-weighted squared discharge changes under the same
hard equations. It stops this first solve when the original constraints pass,
then maximizes revenue. During revenue optimization, OpenSHOP keeps the best
physical reconstruction observed so far, including when the time budget
expires. Finer replay is still required for acceptance. An already feasible
supplied plan skips the first solve and is retained if refinement makes it worse.

Affine terms are separated from nonlinear expressions before derivative
preparation. Affine rows with the same coefficients constrain the same quantity,
so their permitted ranges are intersected before the solve. The Ipopt adapter
identifies variables that occur only linearly
and restricts its limited-memory curvature approximation to the remaining
coordinates. This uses a prepared variable permutation; physical variable IDs
and returned array order are unchanged. The sparse derivative callbacks reuse
allocated buffers.

Nonlinear dispatch evaluates the integer proposals, and search can change earlier
commitments. Before the first feasible schedule, dispatch can try several
distinct assignments from one SCIP solve. Later proposals reuse the hydraulic
grid and transport resolution from the best schedule or the most recent dispatch when no
feasible schedule is available.
The proposal objective is **not a global bound**. POUNCE's optimizer
is exercised in comparison tests, rather than exposed as a user option.

`validation` reports water balance, pressure and operating residuals on the
returned grid. An optimized schedule is marked feasible after it passes both
physical checks and independent finer replay. `time_error` records the numerical
comparison. A schedule returned by `reconstruct` alone reports feasibility on
its own grid. `solver_status` is Ipopt's termination code, and `iterations`
counts iterations in the reported solve. The feasibility checks establish
neither continuous-time error bounds nor global optimality.

See the [implementation backlog](../TODO.md) for remaining model coverage and
planned solver experiments.

## Plants and pumping

Create a `Plant::new(name, source, target)` and attach each `Unit::new(...)` by
its plant name. Units at a plant share intake, outlet level, optional outlet-head
floor and a tailwater curve of aggregate discharge. Plant flow/power bounds,
ramps and minimum operating times apply to the aggregate. A plant is on when
any of its units is on. Initial aggregate state follows the member units; supply
aggregate output history when their historical observation intervals differ.

Set `unit.mode = UnitMode::Pump` for pumping. Water endpoints always follow
water motion. Pump consumption and generator output are positive magnitudes in
`unit_power` and `plant_power`; the objective subtracts pump consumption. Pump
working head includes the elevation lift, shared tailwater and pipe losses.
`motor_efficiency` applies to pumps. `CommitmentExclusion` permits at most one
named group to operate, while allowing parallel units within the same group.

A variable-flow pump uses `Efficiency::Quadratic` or `Efficiency::Table`.
A fixed-speed pump instead supplies `PumpCharacteristic::new(heads, discharge,
efficiency, head_extrapolation)`, with one discharge and efficiency at each head.
The hydraulic solution determines its discharge; commitment decides on/off.
The single-head policy must explicitly be `Extrapolation::Constant`.

All machines satisfy local work balances. For pumping,
`0.00981 Q H = P η_hydraulic η_motor`; for generation,
`P = 0.00981 Q H η_hydraulic η_electrical(P)`.
The optional `generator_efficiency_curve` maps electrical output to efficiency;
its required shaft power must strictly increase. These equations avoid dividing
by efficiency or inverting the electrical curve during nonlinear trial steps.
Power limits and ramps remain bounds and linear rows. Small local Hessians
are differentiated with fixed-size arithmetic and assembled into the sparse
whole-system Hessian. Gate and hydraulic equations retain their own curvature.


## Time-dependent operating inputs

`ScheduleCase::operations` holds `OperationalSeries` records. An explicit
`Object::Unit`, `Object::Plant`, `Object::Reservoir`, `Object::Tunnel` or
`Object::River` reference identifies its target. `Attribute` names the physical
quantity. Times are absolute hours, values are held until the next knot, and
static data apply before the first knot. The control grid must include every
operating change inside the horizon. Series may retain data outside the horizon.

Preparation resolves these records into numerical arrays. Bounds can tighten
the static domain; they cannot extend a physical curve's domain. Unit/plant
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
aggregate observations use the plant's declared interval. Numerical evaluation
uses the prepared arrays without name lookup or input interpretation.

## Reservoir outlets and level-difference channels

`River::law` selects a physical outlet: `Controlled`, `Orifice`, `Weir`,
`Level`, or `Delta`. Ordinary outlets optimize a gate fraction held over each
control interval. `River::gate` and time-dependent `GateMin`/`GateMax` bound
that fraction. A weir has no gate control. Natural inflow enters after the
reservoir withdrawal and is included in downstream routing and capacity checks.

Orifices satisfy `Q = C a sqrt(max(H − crest, 0))`; weirs satisfy
`Q = C max(H − crest, 0)^(3/2)`. Possible drying requires `allow_dry`.
The nonlinear equations use the square root of wet depth as an unknown rather
than differentiating a square root at zero. A `Level` table supplies full-open
discharge as a nonnegative, nondecreasing function of reservoir mean head.

`LevelFlowCurve::new(reference_levels, curves)` defines a passive signed channel
response. Each curve maps upstream minus downstream level to discharge and
must be nondecreasing and contain `(0, 0)`. Curves are interpolated in either
upstream or downstream reference level; outside that reference range the nearest
curve applies. Channel equations extend each delta-level curve by its end
secants, while raw `value` lookups reject delta levels outside the supplied
domain. A channel connects two reservoirs immediately, with signed discharge,
zero delay, and no gate, natural inflow or historical inventory.


## Distributed river travel times

`RiverTransport::Fixed { delay }` translates releases exactly in hours.
`RiverTransport::Distributed { curves }` supplies `DelayCurve` records containing
a reference flow, ordered delay-bin edges and bin probabilities. Probabilities
must sum to one; they are never silently normalized. A single curve is independent
of flow. Several curves must cover zero through the reach capacity, and their
probability distributions interpolate between neighboring reference flows.

Each release retains its original reference blend. The model forms reference
flows once per release and reuses them for every arrival and inventory
observation. The last reference flow is the total minus the others, preserving
conservation algebraically. Nonlinear derivative assembly only sees the small
piecewise-quadratic reference-flow functions.

Each reach uses the emitting flow partitions and the shifted release boundaries
of its incoming fixed-delay reaches. The arrival integrals use the receiving reservoir's partition, or the
emitting partition when there is no receiving reservoir. Dispersed arrivals are integrated over these
intervals before being passed downstream as mean flows. When needed,
`ScheduleCase::transport_substeps` subdivides each hydraulic step for transport
quadrature (default one). This is a resolution, not a second time grid.
Fixed delays preserve their arrival events regardless of other reaches in
the network.

Dispersed arrivals are piecewise affine in time. Integrating them gives a
piecewise-quadratic storage path when other flows are held over a hydraulic
step. Reconstruction checks the extrema of this path for storage bounds and
level windows; it does not add pressure unknowns at every arrival event.
Finer replay also estimates the head interpolation error and the error from
averaging dispersed arrivals at junctions.

`arrival_volume` and `remaining_volume` expose interval transport calculations
in m³. Arrival fractions integrate the nonnegative pieces of the trapezoidal
arrival density directly. Remaining inventory integrates survival probability
directly, avoiding cancellation when only a small tail remains in transit.


Use `problem.river_release_history(&schedule, "Reach")?` to recover the
represented release series for a directed river, including its history.
`arrival_rate(time, side)` evaluates either limit of an arrival jump, and
`minimum_arrival(start, end)` checks all knots in an observation window.

## River operation

`river.operation.flow_ramp` limits changes in upstream interval-average release
in (m³/s)/hour. The allowance is integrated between interval midpoints, including
unequal intervals and time-dependent `FlowRampUp`/`FlowRampDown` rates. Supply
`initial_release` and `initial_interval_hours` for a preceding observation. If
omitted, the last historical release and its duration supply that reference;
without either, the first ramp has no prior observation. These restrictions act
on the total upstream release, including natural inflow and arriving water at
river junctions. They also apply to signed level-difference channels.

`flow_change_cost`, or `Attribute::FlowChangeCost`, charges the absolute change
in successive interval-average releases. It is currency per m³/s of change,
charged once per change. It is not multiplied by interval duration. Both solver
models use the standard convex formulation `d ≥ Q_t − Q_previous`,
`d ≥ Q_previous − Q_t` and minimize the nonnegative cost times `d`.
Reported revenue independently uses the actual absolute flow differences.

Set `minimum_on_flow: Some(q)` when a directed reach must carry either zero
flow or at least `q` m³/s. The model uses the binary rows
`q_min y ≤ Q ≤ capacity y` on total interval-average release. A known previous
release, from `initial_release` or history, must also be zero or in the on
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
horizon. Uniform delay bins give piecewise-linear arrival waves; constraints at
every shifted release/delay edge suffice between knots. Fixed travel times
preserve release jumps, so both sides are checked. The start uses its right
limit and the end its left limit. A changing minimum uses the matching side
of its own control boundary.

These rows share the same release-dependent reference fluxes as water balance
and transit inventory. They do not add separate nonlinear blending variables.
At distributed river junctions, the statement applies to releases represented
on the integration intervals derived from hydraulic steps and incoming arrival
events. The effect of projecting dispersed arrivals onto interval releases
is checked by finer quadrature. `RiverTransport::arrival_rate(release, flow, time, side)`
evaluates the downstream rate from an individual constant release directly.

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

Windows crossing the horizon start require complete `history_grid`/`history_flow`
data. History records interval rates and must end at the horizon start. Windows
are never shortened to fit available history. Active volume windows and period
ramps must finish within the horizon. `Object::FlowRequirement(name)` accepts
time-dependent `FlowMin`, `FlowMax` and `Inflow` inputs.

Preparation integrates interval overlaps into sparse linear equations. The same
rows constrain commitment proposals and nonlinear dispatch. Results expose
`observed_flow` and `observed_volume` in requirement order; the latter includes
the previously counted water at its initial vertex.


## Reservoir level ranges

`ReservoirOperation::level_windows` contains `LevelWindow` records with absolute
start/end hours and a maximum level range in metres. Window endpoints inside
the horizon must be control vertices. A window ending after the horizon
constrains the known prefix; a window starting earlier requires complete
`StorageHistory` in `ReservoirOperation::history`. Historical storage is linearly
interpolated in time before applying the level–storage curve. Its final record
must equal the supplied initial storage.

One unknown lower level bounds all surfaces in a window. The equations include
river-arrival vertices between control times, rather than checking control
endpoints alone. Physical reconstruction also checks the interior extrema of
the quadratic storage path for dispersed arrivals. Monotonicity of the
level–storage curve ensures these are the extrema of level as well.
Validation includes the historical extrema in the level range.
A zero range therefore enforces a constant surface without changing the curve.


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


## Discrete tunnel gates

A nonempty `Tunnel::gate_positions` lets optimization select among its ordered
positions in `[0, 1]`. Static and initial openings must be listed positions.
An `Opening` time series is a hard schedule after its first knot; preceding
intervals retain the full declared choice. Empty `gate_positions` keeps the
opening prescribed, including arbitrary continuous scheduled values.

SCIP proposes unit states and gate positions together. The physical head
bounds give a discharge range for each gate position. Nonlinear dispatch
solves the pressure law at the selected position. Search exclusions include both unit and gate
decisions, so fixing all units does not lock free gates.

`gate_adjustment_cost` charges each absolute position change, including the
change from `initial_opening` (or the static opening if omitted). Public results
include physical `tunnel_opening` and total `gate_adjustment_cost`.

Every positive position is prepared as a resistance in the equation
`H_source − H_target = resistance Q |Q|`. For the head-multiplier convention this
resistance is `loss_factor/opening`; for a gate-loss curve it is
`loss_factor + G(opening)`. This algebraic normalization keeps pressure residuals
in metres even at a small opening. Zero remains a disconnected gate.

## Gate interlocks and closure waits

`TunnelInterlock::new(name, tunnels)` bounds how many listed gates have positive
positions. `min_open` and `max_open` apply even when flow is zero. Time-dependent
`MinOpen` and `MaxOpen` series use `Object::TunnelInterlock(name)` and must contain
integer counts.

A `ClosureWait` names a subgroup of tunnels, protected plants, a wait in hours,
and any `initial_remaining` wait. Closing any member requires every unit in the
protected plants to remain stopped throughout that wait. A later reopening does
not cancel it. Changes between two positive positions do not count as closures.
Initial unit history must already cover the elapsed part of a pending wait.
Several groups express different closure obligations without direction-specific
special fields. These are operating restrictions, independent of flow direction.

Closure indicators follow exact linear transition rows and need only continuous
bounds: the gate choices already determine their binary values. The same rows
constrain proposals and fixed-decision nonlinear dispatch. Lean proves this
transition identity and the shutdown implication in real arithmetic, together
with the conditional pressure-row implication. It does not verify floating-point
execution or prove the optimization result globally optimal.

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

## Priced operating targets

`ScheduleCase.soft_constraints` declares targets whose deviations have a price
and an explicit maximum. Reservoir storage or level is assessed at one control
vertex. Unit or plant power and discharge are averaged over a specified window
whose endpoints must lie on the control grid. Unequal interval durations retain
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
`unit_power` and `plant_power`. The same target equations and costs enter the integer proposal and nonlinear
dispatch models; measured reservoir levels use the actual storage curve during
nonlinear dispatch.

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
Finer replay holds the allocation and recalculates the operating points at
the replayed heads. The reserve qualification budgets persist at restart.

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

`HeadGuess` carries its own grid and node-by-interval head values. Its grid must
span the horizon, and each value must be finite. Reconstruction takes the
duration-weighted mean of this starting profile over each hydraulic step.
Returned controls retain the solution's complete head profile and time grid.

Pressure-connected reservoirs, junctions, tunnels, level-difference channels
and fixed-speed pumps share a partition. Held adjustable discharges do not
couple instantaneous pressure equations. River feedback cycles share a
partition, and machine energy uses the intersections of its endpoint cells.
Automatic refinement operates on these local partitions; all water volumes
and operating decisions remain coupled in one nonlinear optimization.
