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


# 1. What is built. Each part has the name of its attribute.
class Valley(op.Watercourse):
    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    g1 = (
        op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
        .penstock_loss(0.002)
        .start_cost(100)
        .minimum_up("4h")
    )
    station = op.Plant(lake, sea, [g1])


valley = Valley()
lake, station = valley.lake, valley.station

# 2. A case: some hours, with what is observed, expected and limited in them.
start = datetime(2026, 3, 2)
noon, end = start + timedelta(hours=12), start + timedelta(days=1)
prices = [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3  # or from a database

base = (
    valley.case(start, end, every="1h")
    .observe({lake.level: 100.0})
    .expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.009})
    .limit(
        grid=station.power <= {start: 25.0, noon: 10.0},
        ramp=station.power.rate().abs() <= 12,
        firm=(station.power.mean(every="12h") >= 6).or_pay(80),
        available=[unit.running <= 1 for unit in valley.parts(op.Turbine)],
    )
)
morning = base.solve(time_limit="10s")

# 3. Read the result with the same expressions.
morning[station.power.total(every="1d")]  # MWh each day
morning.select(valley.price, lake.level, station.power)  # a dict of columns
morning.limits["firm"].cost

# 4. Studies are other cases. What is not said again stays as it was.
no_grid = base.drop("grid").solve(time_limit="10s")
higher = base.expect({valley.price: [1.1 * price for price in prices]}).solve(time_limit="10s")

# 5. At noon a gauge shows less water than planned.
afternoon = (
    base.continue_from(morning, at=noon).observe({lake.level: 97.5}).solve(time_limit="10s")
)
```

## The idea

**What is built is apart from what changes.** A class holds the components and
nothing else. Prices, inflows, levels and limits usually come from a database at
run time, and enter a case.

**A case is told step by step.** Each step is a verb and returns another case:

| Step | Says |
| --- | --- |
| `observe({quantity: past})` | The state at the start, and the past: levels, flows, running units |
| `expect({quantity: values})` | What comes from outside: prices, inflows, the tide, the value of water |
| `limit(name=...)` | What operation must respect, or pay for |
| `drop(name)` | Lifts a limit |
| `continue_from(schedule, at=...)` | Starts where a schedule has been carried out until then |
| `validate()`, `solve()`, `simulate(...)` | Checks, optimizes, or simulates given decisions |

One rule covers all of them: **what is said later about the same thing replaces what
was said before, and all else stays.** A case never changes, so any number of
studies can branch off one, also in parallel.

**A quantity has one spelling.** `station.power` is a typed expression. It is
observed, limited, read from a schedule and prescribed in a simulation:

| Purpose | Expression |
| --- | --- |
| Limit | `station.power.mean(every="1d") >= 6` |
| Price of breaking a limit | `(station.power >= 6).or_pay(80, up_to=2)` |
| Condition | `(lake.level - sea.level >= 118).when(g1.running)` |
| Read | `schedule[station.power.mean(every="1d")]`, `schedule.trace(station.power)` |
| Prescribe | `case.simulate({g1.flow: [12.0] * 24})` |

**Settings are chained.** What a component must have is an argument. Every other
setting is a method that returns a changed copy, so there is one way to write it
and an editor lists what is possible. A setting given as an argument raises an error that
shows how to write it.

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

**Time is calendar time.** Durations have units (`"45m"`, `timedelta`); types
reject a bare number. `every="1d"` follows midnight in the time zone of the case,
also on the 23-hour day in spring. A period that is only partly inside the case
is an error unless `partial="clip"` or `"drop"` says otherwise. The time between
decisions can change on the way: `every={start: "15m", tomorrow: "1h"}`.

## Values from a database

A value is a number, a column with one number for each interval, or numbers with
their own times: a mapping `{time: value}`, a `Series`, or a pandas series whose
index has dates. Numbers with times are placed by their times:

- **A series must cover the case, or the period that a limit concerns.** It may be longer.
  If it begins late, ends early or lacks rows, that is an error, since a missing row says
  nothing. Rows are missing where a step is more than half as long again as those on both
  sides of it. The last value lasts as long as the one before it.
- **A mapping states steps**, and each value holds until the next, the last one for ever.
  Values that are stored only when they change are such steps: `dict(series)`. A limit
  begins with its first step. What a case expects must be known from the start, and a
  mapping of several prices must also reach the end.
- **Values change when decisions can.** Prices by the quarter in a case with hours are an
  error: take their mean, or use `every="15m"`.
- A missing value, `None` or not-a-number, is an error. In an upper limit `math.inf`, and
  in a lower one `-math.inf`, says that nothing is limited, so one series can state a limit
  for some hours only. A window that includes such an hour is not limited either.
- If the bound of a mean changes within a window, its own mean counts. A total has one
  bound for each whole period. With `partial="clip"`, a period that is half known has half
  the bound.
- The index of a pandas series holds times, or only counts the rows. Text is an error.

In a time zone, the two hours that a clock repeats in autumn are equal as keys of a mapping,
so one is lost. Lists and series keep both. Mappings can use times in UTC. A type checker
takes a `pandas.Timestamp` for possibly missing; `.to_pydatetime()` settles it.

```python
base.limit(
    grid=station.power <= read("station.max"),
    available=[unit.running <= read(f"{unit.name}.available") for unit in valley.parts(op.Turbine)],
)
```

A name can stand for several limits. They are reported as `available[g1]`, and
`drop("available")` lifts all of them. Names that come from a table go in as
`base.limit(**{row.name: station.power <= row.most for row in rows})`.

`observe` takes the level or the storage of a reservoir. After `continue_from`, values
with times change what the schedule did from the first of them on, and what was before
stays:

```python
base.continue_from(morning, at=noon).observe({g1.running: {ten_past_eleven: 0}})
```

This unit tripped at 11:10. Its flow and power are as scheduled until then and zero after,
so a mean or a ramp that looks back still works. **What is observed says how it was, and a
limit how it may be.** Without a limit, the solver may start the unit again at noon:

```python
tripped.limit(outage=g1.running <= {noon: 0, evening: 1})
```
 As a number, `running` or `opening` says
how it is just now, for the last second before the start. Any other number, and the
level or storage of a reservoir, replaces the whole past of its quantity. If somebody has
started a unit that the schedule left stopped, its flow and power become unknown, unless
they are observed too. The rates of change over the start then compare with the time
since the unit changed, for every unit.

Results go the other way without an adapter:

```python
polars.DataFrame(schedule.select(lake.level, station.power))
pandas.DataFrame(schedule.select(lake.level, station.power))
numpy.asarray(schedule[station.power])
```

A case can also start where a schedule ends, as when each day has one of its own. Means,
ramps, ranges and changes from the day before then still work:

```python
tomorrow = valley.case(end, end + day, every="1h").expect(...).continue_from(today)
```

A case remembers what each quantity did, and not what each limit saw. A new limit has
the same past as one that was there before.

`schedule[...]` and `schedule.trace(...)` give a `Series`: a sequence of numbers
that also has `times` and `ends`. `select` gives a `Table`, a `dict` of columns.
Storage and level are read at the beginning of each interval, and at the end as
`schedule[lake.level.at(schedule.end)]`. Cases, schedules and tables show themselves in a
notebook.

`solve` returns a verified schedule or raises an error. A simulation may break limits, and
`schedule.violations` lists where it leaves the range of a reservoir or unit, or a limit:
name, time and distance.

The power of a pump counts as positive, as its consumption, also in a sum with turbines. A
sum over all plants is thus what they generate and consume together, and there is no net
power to limit.

## The watercourse as a class

A class body is a list of definitions, each with a name. Python users know it from
`dataclass`, `Enum`, pydantic and Django. Names are written once: Python itself tells
each component what it was assigned to, through `__set_name__`, and no metaclass is
involved. A tuple counts as its items, `lakes[0]`, `lakes[1]` and so on.

A watercourse that is built from a table takes the same components as an argument.
Each then needs a `name=`:

```python
lakes = [op.Reservoir(storage=row.storage, level=row.level, name=row.name) for row in rows]
valley = op.Watercourse([*lakes, *plants])
```

A limit in a class body would do nothing, so it raises an error that points to
`limit`. So does a component that hides a method such as `case`.

## Reserves

Power held back for a reserve is a quantity that the solver decides, `fcr.up`. An
obligation, its price and the most that can be sold are then ordinary limits:

```python
fcr = op.Reserve([g1, g2], response="30s")

case.expect({fcr.up.price: 12.0}).limit(
    owed=(fcr.up >= 3).or_pay(300),
    offered=fcr.up <= 6,
)
schedule.select(station.power, fcr.up, first=fcr.up.on(g1))
```

`unit.reserve_available`, which is 1 unless expected otherwise, says when a unit may
take part. The core has one price for a shortfall in both directions of a reserve,
and the package says so when they differ. [Reserve products](reserves.md) says how the
Nordic products map to such groups.

## Water values

`lake.water_value` is what one m³ is worth after the case. Every reservoir needs one,
even 0, since a forgotten value would empty the lake. Where the value depends on how
full several reservoirs are, `future_income` takes its place. A cut table is the least
of several expressions, and one that depends on the price of electricity is a
mapping from prices to such tables:

```python
above = lake.storage - 3e6
wet = 0.001 * op.last_week(lake.inflow)
case.expect(
    {
        valley.future_income: op.by_price(
            {
                30.0: op.minimum(24_000 + 0.007 * above + wet, 24_000 + 0.004 * above),
                60.0: op.minimum(45_000 + 0.014 * above + wet, 45_000 + 0.008 * above),
            },
            transit={river.storage: lake.storage},
        )
    }
)
```

A reservoir with both is an error. `last_week` and `transit` follow the core, see
[coupled terminal water values](guide.md#coupled-terminal-water-values). All amounts
are in m³, not million m³. `examples/market.py` uses both reserves and prices.

## Alternatives

### Where the model lives

| Design | Judgement |
| --- | --- |
| `op.Problem([station], price=..., limits=[...])`, after cvxpy | Gave every name twice, `lake = op.Reservoir("Lake")`, and put limits without names in a list. |
| `op.solve(parts, forecast, state, price=, limits=, terminal_value=)` | `solve`, `simulate` and `validate` all repeat the same arguments. |
| An object that is filled, `valley.limit(...)`, after gurobipy | Each cell of a notebook changes it, and a second run adds everything twice. |
| A class with components, price and limits, and studies as subclasses | Built first. Reads well when limits are written in code, but they come from a database, and then need inputs that are declared, used and given in three places. |
| **A class of components, and cases made step by step** | Chosen. |

### How a case is told

At first, forecasts, states and inputs were classes of their own. A user had to
learn when each was needed, and to combine them with `|`. In a case they are the
verbs `expect` and `observe`, and the quantities themselves are the keys.

The first version with steps mixed nouns and verbs, `case.forecast(...).price(...)`.
A price is as much an expectation as an inflow, and so is the value of water after
the case, so all of them go into `expect`.

From Altair come settings that are chained, objects that show themselves in a notebook,
and errors that list what is possible. Its strings, `"price:Q"`, were left out, since no
type checker can read them, and so were its operators that combine charts.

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

### What a result is

NumPy arrays would be a dependency, and lose their times. Plain lists lose
them as well. The Arrow interface would avoid copies, but a schedule is small and
the interface takes much code. A read-only mapping looked right, but pandas reads
it as one row of text without an error, so `Table` is a true `dict`.

## Choices worth questioning

- `==` between a quantity and data makes a limit, and between two quantities it
  compares them, so that quantities can be dictionary keys.
- Every reservoir needs an inflow, even 0, since a forgotten inflow would give a
  plausible but wrong schedule. A river has none unless expected.
- `expect` refuses what the watercourse lacks, which finds mistakes, so one mapping
  cannot serve several watercourses.
- Expected quantities have no arithmetic. `1.1 * price` is done on the numbers.
- `-20 <= flow <= 20` cannot work in Python, which would drop one side. It is an
  error for `ty` and when run; use `flow.between(-20, 20)`.
- A quantity stands best on the left of a comparison. A column of polars or pandas
  on the left claims the operator, and is refused when run. A NumPy array is not.

## Checks

- The limits in the [user guide](guide.md#limits), written in Python, give the
  same JSON, and `examples/cascade.py` gives the case in
  `examples/data/cascade.json` and the same income as the Rust example.
- `tests/typing_mistakes.py` holds 55 wrong lines that `ty` must reject. The
  whole package passes with every `ty` rule but one set to an error.
- Prescribing the decisions of a schedule with reserves earns the same, units keep
  reserves within their range, and the value of the remaining water equals a separate
  calculation from the cut table.
- Three rolled horizons balance water, and `continue_from` keeps what the core's own
  `restart_case` keeps. A corrected level leaves units, rivers and the start as they were.
- Limits of `math.inf` leave the income of a schedule unchanged. A unit that trips keeps
  the flow and power before it, also in a limit on flow and arrivals together.
- The past of arrivals that Python keeps for each river equals the one that the core keeps
  for each limit.
- The day in autumn with 25 hours keeps 25 prices, inflows and limits.
- The value of inflow equals what one more m³/s earns when the case is solved again.

## Structure

The Python layer is plain Python without dependencies. It writes a `ScheduleCase` as
JSON and reads trajectories by name. The Rust module `_native` has four functions,
`solve`, `simulate`, `check` and `circle`, and one class, `Solution`. The interpreter
lock is released during a solve, so threads can solve in parallel.

## Known limits

- After Ctrl-C the `KeyboardInterrupt` comes at once, but the solver thread runs
  until its time limit, since the core cannot be cancelled.
- A schedule can be continued only from between two of its intervals, or from its end.
- A limit that looks back on river arrivals before the first schedule needs them to be
  observed, although they follow from the past releases.
- `violations` does not list heads, openings, states or the ramp of power.
- `validate` names all that is missing at once, but only the first of other errors.
- An `InfeasibleError` does not say which limit cannot be kept.
- Not yet in Python: which cut decided the value of the remaining water, water values
  in currency per MWh, saving a case or a schedule, and progress during a solve.
- There are no wheels. The package builds inside `nix develop`, which supplies
  SCIP and PIQP, and CI does not run its tests.

## Proposed changes to the core

In order of value to Python:

1. **Separate the watercourse from what is observed and expected in `ScheduleCase`.**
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
7. **Errors that name the limit or object as data**, not only in the message, also
   when no schedule is feasible.
