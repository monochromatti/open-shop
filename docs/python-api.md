# Python API

This page states the design of the `openshop` Python package in `python/`, the
alternatives it was compared with, and what remains to be done. The package
solves, simulates, bounds and continues schedules with the Rust core.

```sh
nix develop
cd python && uv sync && . .venv/bin/activate
maturin develop --release
pytest && ty check && ruff check
```

The package has no dependencies. It takes numbers from, and gives them to, any
library for arrays or tables.

## In one page

```python
from datetime import datetime, timedelta

import openshop as op


# 1. The watercourse is a class. Each part and each limit has the name of its attribute.
class Valley(op.Watercourse):
    spot = op.Input()  # a number that each forecast gives anew
    cap = op.Input()

    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=100)
    station = op.Plant(lake, sea, [g1])

    price = spot - 2.5
    terminal_value = 0.009 * lake.storage

    grid = station.power <= cap
    ramp = abs(station.power.rate()) <= 12
    firm = (station.power.mean(every="12h") >= 6).or_pay(80)


valley = Valley()
lake, station = valley.lake, valley.station

# 2. A forecast, whose times are when decisions can change, and the present state.
start = datetime(2026, 3, 2)
noon = start + timedelta(hours=12)
forecast = op.Forecast(
    op.times(start, start + timedelta(days=1), every="1h"),
    {
        valley.spot: [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3,
        valley.cap: {start: 25.0, noon: 20.0},
        lake.inflow: 6.0,
    },
)
valley.validate(forecast, {lake.storage: 3e6})  # optional: all input errors, no solving
schedule = valley.solve(forecast, {lake.storage: 3e6}, time_limit="10s")

# 3. Read the result with the same expressions.
schedule[station.power.total(every="1d")]                # MWh each day
schedule.select(valley.spot, lake.level, station.power)  # a dict of columns
schedule.limits[valley.firm].cost

# 4. Continue from noon with a measured storage and other prices.
state = schedule.state_at(noon) | {lake.storage: 2.9e6}
higher = forecast | {valley.spot: [1.1 * price for price in forecast[valley.spot]]}
valley.solve(higher, state, start=schedule, time_limit="10s")


# 5. A study is a subclass.
class Outage(Valley):
    ramp = None                                          # lifted
    outage = Valley.g1.running <= {start: 0, noon: 1}    # added
```

## The idea

**A quantity has one spelling.** `station.power` is a typed expression. It
limits power before a solve, reads it from a schedule, states its past and
prescribes it in a simulation:

| Purpose | Expression |
| --- | --- |
| Limit | `station.power.mean(every="1d") >= 6` |
| Price of breaking a limit | `(station.power >= 6).or_pay(80, up_to=2)` |
| Condition | `(station.power >= 6).when(g1.running)` |
| Read | `schedule[station.power.mean(every="1d")]`, `schedule.trace(station.power)` |
| Prescribe | `valley.simulate(forecast, state, {g1.flow: [12.0] * 24})` |
| Value of water | `0.009 * lake.storage`, `op.minimum(cut_1, cut_2)` |

**Every run is told by quantity.** The past, the time ahead and a plan have the
same form, a mapping from a quantity to its course:

```python
op.State({lake.storage: 3e6, g1.flow: 12.0})      # what has happened
op.Forecast(times, {lake.inflow: 6.0, spot: prices})  # what is known to come
valley.simulate(forecast, state, {g1.flow: plan})    # what we decide
```

**Inputs are objects.** `lake.inflow` belongs to the lake, and an `op.Input()`
to no component. A misspelt input is an undefined variable, which any editor
marks. Inputs have the arithmetic `+ - * /`, enough for `0.9 * spot - 3`; anything
else is done on the numbers before they enter the forecast. `validate` and
`solve` refuse a forecast that lacks an input, and name all that are missing.

**Types state what the solver supports.** A limit that cannot be priced has no
`or_pay`, a storage has no `mean`, and the range of a level can only be limited
from above. An editor then offers only what works, and `ty` reports the rest:

| Quantity | Views |
| --- | --- |
| Flow, power | itself, `always()`, `mean`, `total`, `rate()`, `change()` |
| Storage | itself, `at(t)`, `rate()`, `change()` |
| Level | as storage, and `range(every=)` |
| `lake.level - sea.level` | a head, which may be limited `when` a unit runs or starts |
| Head at a junction, gate opening, open gates, running | itself |
| Reserve | itself; `or_pay` takes one number; `on(unit)` can be read and prescribed |

**Runs do not change a watercourse.** It holds no forecast and no state, so one
object serves every run, also in parallel. `with_limits` returns another one, and
`forecast | {...}` and `state | {...}`
return a scenario and a corrected state. A schedule starts at the time of its
state, also within a forecast that began earlier, so a rolling horizon is a
loop over `solve` and `state_at`.

**Time is calendar time.** Durations have units (`"45m"`, `timedelta`); types
reject a bare number. `every="1d"` follows midnight in the time zone of the
forecast, also on the 23-hour day in spring. A period that is only partly inside the
horizon is an error unless `partial="clip"` or `"drop"` says otherwise.

## The watercourse as a class

A class body already is what we need: a list of definitions, each with a name.
Python users know it from `dataclass`, `Enum`, pydantic and Django.

- **Names are written once.** `lake = op.Reservoir(...)` names the reservoir
  `lake`, in tables and in errors. The same holds for limits, so an error says
  `firm: ...` and a result is `schedule.limits[valley.firm]`.
- **Studies are inheritance.** A subclass adds, replaces or lifts what it needs.
- **Loops work.** A tuple counts as its items, `lakes[0]`, `lakes[1]` and so on:
  `floors = tuple(lake.level >= 12 for lake in lakes)`.
- **Arguments work.** `__init__` can pass `limits=` and `price=` on to
  `super().__init__`, computed from its own arguments.

As `Enum` and `NamedTuple` can also be called, a watercourse built from a database
takes the same parts as arguments. Each part then needs a `name=`:

```python
lakes = [op.Reservoir(storage=row.storage, level=row.level, name=row.name) for row in rows]
valley = op.Watercourse([*lakes, *plants], price=spot, limits=[...], terminal_value=...)
```

Two mistakes would pass silently in a class body, so both raise an error when the
class is defined: comparing two quantities, which gives `False` and no limit, and
an attribute that hides a method such as `solve`.

## Reserves

Power held back for a reserve is a quantity that the solver decides, `fcr.up`. An
obligation, its price and the most that can be sold are then ordinary limits:

```python
fcr = op.Reserve([g1, g2], response="30s", up_price=fcr_price)
owed = (fcr.up >= 3).or_pay(300)
offered = fcr.up <= 6

schedule.select(station.power, fcr.up, first=fcr.up.on(g1))
```

The core has one price for a shortfall in both directions of a reserve, and the
package says so when they differ. [Reserve products](reserves.md) says how the
Nordic products map to such groups.

## Water values

A cut table is the least of several expressions, and one that depends on the price
of electricity is a mapping from prices to such tables:

```python
above = lake.storage - 3e6
wet = 0.001 * op.last_week(lake.inflow)
terminal_value = op.by_price(
    {
        30.0: op.minimum(24_000 + 0.007 * above + wet, 24_000 + 0.004 * above),
        60.0: op.minimum(45_000 + 0.014 * above + wet, 45_000 + 0.008 * above),
    },
    transit={river.storage: lake.storage},
)
```

`last_week` and `transit` follow the core, see [coupled terminal water
values](guide.md#coupled-terminal-water-values). All amounts are in m³, not
million m³. `examples/market.py` uses both reserves and prices.

## Data in and out

A number, a list, steps `{time: value}` and any column that can be looped over
are values. Neither side needs an adapter:

```python
op.Forecast(frame["time"], {spot: frame["spot"], lake.inflow: frame["inflow"]})  # polars
op.Forecast(frame.index, {spot: frame["spot"], lake.inflow: 6.0})                # pandas

polars.DataFrame(schedule.select(lake.level, station.power))
pandas.DataFrame(schedule.select(lake.level, station.power))
numpy.asarray(schedule[station.power])
```

`schedule[...]` and `schedule.trace(...)` give a `Series`: a sequence of numbers
that also has `times` and `ends`. `select` gives a `Table`, a `dict` of columns
that prints as a table, also in a notebook.

## Alternatives

### Where the model lives

The first versions had `op.Problem([station], price=..., limits=[...])`, after
cvxpy. It gave every name twice, `lake = op.Reservoir("Lake")`, put limits
without names in a list, and made a problem out of what users call a watercourse.
These were compared on paper, except the class, which was tried first with `ty`.

| Design | Judgement |
| --- | --- |
| `op.solve(parts, forecast, state, price=, limits=, terminal_value=)` | No new concept, but `solve`, `simulate` and `validate` all repeat the same arguments. |
| `valley.reservoir("Lake")`, `valley.limit(...)`: an object that is filled | Familiar from gurobipy. Each cell of a notebook changes it, a second run adds everything twice, and names are strings. |
| `limits` as a method that yields them | Plain Python, but `self.` on every quantity, and the limits have no names. |
| **A class body** | Chosen. Names once, studies by inheritance, and still callable for data. |

The price is a small metaclass, whose only task is to give names. Type checkers
need to know nothing about it.

### How a limit is written

Three rivals were sketched as typed stubs and given the same ten mistakes, such
as a misspelt name, a lower bound on a range, or a priced limit that the solver
cannot price. The count is how many `ty` reports before the program runs. These
sketches were ours, so take the counts as an indication.

| Design | Found | Why not |
| --- | --- | --- |
| Rust structures mirrored as dataclasses, objects linked by name | 2 of 10 | Verbose, and every name is an unchecked string. |
| cvxpy: one `Expression` class, `Problem(Maximize(...), constraints)` | 6 of 10 | Suggests that any convex expression is accepted. The core has fixed physical laws and one form of limit. |
| Names as strings, `op.col("Station.power").mean("1d")` | 3 of 10 | Reads well, but nothing knows that a lake has no power. |
| **Typed quantities of components** | each equivalent is reported | Chosen. |

Taken from cvxpy: comparisons that make limits, a list of them, and a problem
that is solved more than once. Left out: `Maximize`, because the objective is
always income; `Parameter` and `.value`, because solving should not change the
model that was solved. Also rejected on paper: `lake >> station >> sea`, which
cannot name the river of an outfall; a network with `add(...)`, which can be
incomplete at any time; and tables of components, which lose types.

### How a problem refers to data that it does not have yet

The first version used polars expressions, `price=pl.col("price")`. That made
polars a dependency, and a misspelt column was found only by solving. Four
designs without it were given six mistakes: an input misspelt where it is used
or given, one forgotten, two swapped, a decision given as data, and text given
as numbers. Swapping concerns only the first design, where the order of the
arguments tells inputs apart.

| Design | Found | Judgement |
| --- | --- | --- |
| No inputs: a function builds a new problem from the numbers | 5 of 6 | Simplest to explain. The quantities are made inside the function, so reading a result needs them handed out again. |
| **Inputs as objects, which are the keys of a forecast** | 4 of 5 | Chosen. A forgotten input is found when solving starts. |
| A forecast class with a field for each input, `Day.spot` | 5 of 5 | Best checked, but a class cannot be written in a loop over lakes. |
| Names as strings, `op.col("spot")` | 2 of 5 | The weakness that we wanted to remove. |

The third design is within reach where it fits. A function of one's own makes a
type checker ask for every input:

```python
def day(times: Sequence[datetime], *, prices: op.Column, inflow: op.Column) -> op.Forecast:
    return op.Forecast(times, {spot: prices, lake.inflow: inflow})
```

### What a result is

NumPy arrays would be a dependency too, and lose their times. Plain lists lose
them as well. The Arrow interface would avoid copies, but a schedule is small and
the interface takes much code. A read-only mapping looked right, but pandas reads
it as one row of text without an error, so `Table` is a true `dict`.

## Choices worth questioning

- `==` between a quantity and data makes a limit, and between two quantities it
  compares them, so that quantities can be dictionary keys.
- Every reservoir needs an inflow in the forecast, even 0, since a forgotten
  inflow would give a plausible but wrong plan. A river has none unless stated.
- Values that a forecast gives but the watercourse does not use are ignored, so that
  one forecast can serve several watercourses.
- `-20 <= flow <= 20` cannot work in Python, which would drop one side. It is an
  error for `ty` and when run; use `flow.between(-20, 20)`.
- Known data may stand on either side of a comparison, except a column of polars
  or pandas on the left, which claims the operator. Both are refused when run.

## Checks

- The limits in the [user guide](guide.md#limits), written in Python, give the
  same JSON, and `examples/cascade.py` gives the case in
  `examples/data/cascade.json` and the same income as the Rust example.
- `tests/typing_mistakes.py` holds 45 wrong lines that `ty` must reject. The
  whole package passes with every `ty` rule but one set to an error.
- Prescribing the plan of a schedule with reserves earns the same, units keep reserves
  within their range, and the value of the remaining water equals a separate
  calculation from the cut table.
- Three rolled horizons balance water, and `state_at` keeps what the core's own
  `restart_case` keeps.
- Checked once by hand, outside the tests: forecasts from NumPy, pandas, polars and
  Arrow give the same income, and calendar periods agree with those of polars in
  1,047 of 1,080 random cases. The others are periods of 6 or 12 hours when clocks
  change, where polars leaves midnight and noon and this package does not.

## Structure

The Python layer is plain Python without dependencies. It writes a `ScheduleCase` as JSON and reads trajectories by
name. The Rust module `_native` has four functions, `solve`, `simulate`,
`check` and `circle`, and one class, `Solution`. Writing a case of 672 intervals takes
about 20 ms. The interpreter lock is released during a solve, so threads can
solve in parallel.

## Known limits

- After Ctrl-C the `KeyboardInterrupt` comes at once, but the solver thread runs
  until its time limit, since the core cannot be cancelled.
- A limit that looks back on river arrivals needs the past arrivals in the state,
  although they follow from the past releases.
- `validate` names all missing inputs and storages at once, but only the first of
  other errors.
- Not yet in Python: which cut decided the value of the remaining water, saving a
  schedule, and progress during a solve.
- There are no wheels. The package builds inside `nix develop`, which supplies
  SCIP and PIQP, and CI does not run its tests.

## Proposed changes to the core

In order of value to Python:

1. **Separate the watercourse from the forecast and state in `ScheduleCase`.**
   Python already does so. The core would then prepare the topology once for a
   rolling horizon.
2. **Cancellation.** Let `SolveOptions` carry a stop flag into `Deadline`, which
   already accepts one. This removes the first limit above and allows progress
   reports.
3. **`observe(schedule, quantity, measure, window)`.** Python repeats the means,
   changes and ranges that the core uses for limits. One definition is safer.
4. **Start from a schedule on a shifted horizon.** `controls_on` in
   `python/src/lib.rs` maps controls by name and time, and belongs in the core.
5. **Past arrivals from past releases**, computed by the river equations.
6. **Limits on reserves in the one form of `Limit`.** Requirements, maxima and
   shortfall prices would then be ordinary limits, with a price for each direction.
7. **Errors that name the limit or object as data**, not only in the message.
