# Python API

This page shows how to use the `straum` Python package in `python/`, which solves,
simulates, bounds and continues schedules with the Rust core. [CONTRIBUTING](../CONTRIBUTING.md)
says how to build it, and [the design notes](#design) why it looks as it does.

The package has no dependencies. It takes numbers from, and gives them to, any
library for arrays or tables.

## In one page

```python
from datetime import datetime, timedelta

import straum as op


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
# Pass `start=` to warm-start across changed forecasts, water values, static properties or longer windows.
no_grid = base.drop("grid").solve(start=morning, time_limit="10s")
higher = base.expect({valley.price: [1.1 * price for price in prices]}).solve(
    start=morning, time_limit="10s"
)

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
| `continue_from(schedule, at=...)` | Starts where a schedule has been carried out until then (copies state, history and warm-start) |
| `validate()`, `solve(start=...)`, `simulate(...)` | Checks, optimizes (optionally warm-starting from an earlier schedule), or simulates given decisions |

One rule covers all of them: **what is said later about the same thing replaces what
was said before, and all else stays.** A case never changes, so any number of
studies can branch off one, also in parallel. Passing `start=` to `solve` supplies
only initial controls (without copying state or history) and overrides any warm-start
from `continue_from`.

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
  nothing. Rows are missing where a step is more than half as long again as the one before
  it and the one after it. The last value lasts as long as the one before it.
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

A plain number for `running` or `opening` says how it is just now, for the last second
before the start. Any other plain number, and the level or storage of a reservoir, replaces
the whole past of its quantity. If somebody has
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

Times in a case and its schedule are dates, or hours as numbers if the case was made with
numbers, `valley.case(0, 24, every="1h")`. A type checker knows which: `op.Case` and
`op.Schedule` have dates, and `op.Case[float]` and `op.Schedule[float]` have numbers. Limits
that functions make have types such as `op.PriceableLimit`, which has `or_pay`.

`schedule[...]` and `schedule.trace(...)` give a `Series`: a sequence of numbers
that also has `times` and `ends`. `select` gives a `Table`, a `dict` of columns.
The core reads them as its limits do. Storage and level are read at the beginning of
each interval, and at the end as `schedule[lake.level.at(schedule.end)]`; a head is its
mean in each interval. The first rate or change of a flow or power counts where the case
knows the interval before the start. Cases, schedules and tables show themselves in a
notebook.

`solve` returns a verified schedule or raises an error. A simulation may break limits, and
`schedule.violations` lists what it breaks, the worst first: the name of a limit, or a
quantity such as `lake.storage` that leaves the range of its component, with the time,
distance and unit, and `since`, when it is first broken. What breaks first is often the cause
of the rest.

A search that fails says why, and the error has the evidence: the `nearest` attempt with its
`violations`, any `upper_bound`, whether the search was `out_of_time`, and the `log` of its
steps. What the nearest attempt breaks is a clue, not a proof. If a `gap` was asked for and
not reached, `GapNotReachedError` has the verified `schedule` with its `bound`.

`schedule.bound` holds for the time steps of the case. A schedule that needs finer steps has
no `gap` there, and `schedule.find_bound(time_limit="30s")` calculates one on its own steps.

```python
try:
    schedule = case.solve(progress=print)
except op.NoSolutionError as error:
    for broken in error.nearest.violations if error.nearest else ():
        print(broken)  # pond.storage is 12.4 m³ above its limit at 2026-01-05 07:00:00
```

`progress` is called with each step of the search as it finishes, and `schedule.log` keeps
them.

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
[terminal water values](watercourse.md#terminal-water-values). All amounts
are in m³, not million m³. `examples/market.py` uses both reserves and prices.

### Cuts from the next day

`schedule.income.total` counts changes in the value of water. `schedule.income.to_go` counts
all water that is left, so it can be averaged over what tomorrow may bring and compared
between volumes. `cuts_from_incomes` turns such averages into a value for tonight:

```python
incomes = {
    volume: math.fsum(
        chance * tomorrow(volume, outcome).solve().income.to_go for outcome, chance in odds.items()
    )
    for volume in (0.0, 2e5, 4e5, 8e5)
}
tonight = op.cuts_from_incomes(pond.storage, incomes)
today = case.expect({valley.future_income: tonight.value})
```

`tonight.excess` says how far each sample lies below the cuts. For several reservoirs, give
a tuple of storages and tuples of volumes. See
[cuts from sampled incomes](watercourse.md#cuts-from-sampled-incomes) for what to sample.

### Uncertain days ahead

With forecasts of the days ahead, `value_future` does this for all of them. Today is planned in
detail for its known prices. The forecasts say what tomorrow and later days may bring, and
an archive says how one day follows from another:

```python
# By quantity, for each day ahead: the forecast of that morning, and what came.
archive = [
    {
        valley.price: [(op.Percentiles({10: low, 50: middle, 90: high}), outcome), ...],
        pond.inflow: [(op.Ensemble(members), outcome), ...],
    },
    ...,
]
persistence = op.Persistence.from_archive(archive)
outlook = op.Outlook(
    {valley.price: price_forecasts, pond.inflow: inflow_forecasts},  # One for each day.
    persistence,
    bands={valley.price: (0, 33, 67, 100), pond.inflow: (0, 70, 90, 100)},
)


def day_case(start):
    return (
        valley.case(start, start + timedelta(days=1), every="1h")
        .observe({lake.level: 312.0, pond.level: 151.0})
        .expect(
            {
                lake.inflow: 12.0,
                valley.future_income: 0.029 * lake.storage + 0.0105 * pond.storage,
            }
        )
    )


later = [day_case(tomorrow + timedelta(days=k)) for k in range(outlook.days)]
samples = {pond.storage: [0, 0.5e6, 1e6, 1.5e6, 2e6]}
future = op.value_future(outlook, later, samples, absolute_gap=30)
income = 0.029 * lake.storage + future.tonight.value
schedule = today.expect({valley.future_income: income}).solve()
```

- *Courses.* Each course has one value for each interval of the day: 24 in hourly cases, and
  23 or 25 when the clock changes. Percentiles and ensembles can be used side by side.
  Inflows that rise together are one key, `(upper.inflow, lower.inflow)`, and their courses
  one list, `[*of_upper, *of_lower]`.
- *Archive.* `persistence.reliability` compares the forecasts with what came, by day ahead.
  Correct your forecasts if `error` is several times its `standard_error`, which needs the
  mornings in order. We do not do so by ourselves, because a correction learned from a short
  archive makes good forecasts worse. Without an archive, assume
  `op.Persistence.constant({valley.price: 0.6, pond.inflow: 0.9})`.
- *Bands.* A state is one band of each quantity. More bands follow the forecast more closely,
  and every state adds schedules. The single band `(0, 100)` is a mean forecast, which is quick
  to compare with. A narrow band at the top keeps a rare flood apart.
- *Volumes.* Sample the reservoirs that fill or empty within the days ahead, over all that
  they can reach. They need no observed level on later days, and no `water_value` today. What
  the later days say about their value holds after the last day only. Other reservoirs keep the
  volume and value that you state.
- *Rivers.* With `transit={river.storage: pond.storage}`, water on its way counts with the
  pond that it will reach. Without it, a river keeps its own `water_value`, which is 0 if you
  state none.
- *Work.* There is one schedule for each day, state and combination of volumes. Four days, nine
  states and five volumes make 180, which take about 35 seconds on four processors for a lake
  and a pond.

`examples/uncertain_days.py` runs all of this on made-up data. The mathematics is in the section on
uncertain prices and inflows of the [paper](../paper/paper.pdf).

`examples/day_by_day.py` writes the same recursion out by hand, for made-up prices and floods
whose probabilities are known, and compares it with a mean forecast.

## Known limits

- After Ctrl-C the `KeyboardInterrupt` comes at once, but the solver thread runs
  until its time limit, since the core cannot be cancelled.
- A schedule can be continued only from between two of its intervals, or from its end.
- A limit that looks back on river arrivals before the first schedule needs them to be
  observed, although they follow from the past releases.
- `validate` names all that is missing at once, but only the first of other errors.
- An `InfeasibleError` does not say which limits cannot be kept together. Its `nearest`
  attempt gives a clue, if there was one.
- Not yet in Python: which cut decided the value of the remaining water, water values
  in currency per MWh, and saving a case or a schedule.
- There are no wheels. The package builds inside `nix develop`, which supplies
  SCIP. It needs Python 3.13.

## Design

The Python layer is plain Python without dependencies. It writes a `ScheduleCase` as
JSON and reads trajectories by name. The Rust module `_native` has functions such as
`solve` and `value_future`, and classes such as `Solution` and `Outlook`. The interpreter
lock is released during a solve, so threads can solve in parallel.

Inside the package, as for a user, a quantity such as `unit.flow` is the name of a thing: it
is the key of what is observed and prescribed. `_core_case.py` is the only place that writes
the input of the core, except for the components, which each state their own settings.

A case and a schedule carry the type of their times, dates by default. The default of a type
parameter needs Python 3.13. `tests/typing_mistakes.py` holds lines that `ty` must reject,
and `tests/typing_uses.py` programs that it must accept.

The design was chosen over cvxpy-style expressions, string column names and
dataclasses that mirror the Rust structures, because typed quantities of
components let `ty` report a misspelt name, a lower bound on a range or a limit
the solver cannot price before the program runs.
Results are plain `dict`s keyed by time (`Table`), not NumPy arrays or read-only
mappings: arrays would add a dependency and lose their times, and pandas reads a
read-only mapping as one row of text without an error.

### Choices worth questioning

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

### Proposed changes to the core

In order of value to Python:

1. **Separate the watercourse from what is observed and expected in `ScheduleCase`.**
   Python already does so. The core would then prepare the topology once for a
   rolling horizon.
2. **Cancellation.** Let `SolveOptions` carry a stop flag that `Deadline` checks. A solve could then end at once after Ctrl-C.
3. **Past arrivals from past releases**, computed by the river equations.
4. **Limits on reserves in the one form of `Limit`.** Requirements, maxima and
   shortfall prices would then be ordinary limits, with a price for each direction.
5. **Input errors that name the limit or object as data**, not only in the message, and
   the limits that conflict when no schedule is feasible.
