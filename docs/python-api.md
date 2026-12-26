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

## In one page

```python
from datetime import datetime, timedelta

import openshop as op
import polars as pl

# 1. The watercourse. Water flows between Python objects, not between names.
lake = op.Reservoir("Lake", storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0},
                    inflow=pl.col("inflow"))
sea = op.Boundary("Sea", level=20.0)
g1 = op.Turbine("G1", flow=(5, 20), power=(1, 25), head=(35, 105),
                efficiency=0.9, start_cost=100)
station = op.Plant("Station", lake, sea, [g1])

# 2. Limits and values, written with the quantities of those objects.
problem = op.Problem(
    [station],
    price=pl.col("price"),
    limits=[
        abs(station.power.rate()) <= 12,
        (station.power.mean(every="12h") >= 6).or_pay(80),
    ],
    terminal_value=0.009 * lake.storage,
)

# 3. A forecast, whose rows are the decision intervals, and the present state.
start = datetime(2026, 3, 2)
forecast = pl.DataFrame({
    "time": [start + timedelta(hours=h) for h in range(24)],
    "price": [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3,
    "inflow": [6.0] * 24,
})
schedule = problem.solve(forecast, op.State({lake.storage: 3e6}), time_limit="10s")

# 4. Read the result with the same expressions.
schedule.select(lake.level, station.power, running=g1.running)   # polars DataFrame
schedule[station.power.total(every="1d")]                        # MWh each day

# 5. Continue from noon, with a new forecast and a measured storage.
noon = start + timedelta(hours=12)
state = schedule.state_at(noon) | {lake.storage: 2.9e6}
later = forecast.filter(pl.col("time") >= noon)
problem.solve(later, state, start=schedule, time_limit="10s")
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
| Past | `op.State({station.units[0].flow: {-3.0: 9.0}})` |
| Prescribe | `problem.simulate(forecast, state, {g1.flow: pl.col("plan")})` |
| Value of water | `0.009 * lake.storage`, `op.minimum(cut_1, cut_2)` |

**polars computes what is known; OpenSHOP expressions are what is decided.**
Prices, inflows and bounds are ordinary `pl.Expr`, evaluated on the forecast:
`price=pl.col("spot") - 3`, or `station.power <= pl.col("grid_limit")`. A number,
a list, a `pl.Series` and steps `{time: value}` serve as well. We do not
imitate polars for decisions, since most of its methods have no meaning there.

**Types state what the solver supports.** A limit that cannot be priced has no
`or_pay`, a storage has no `mean`, and the range of a level can only be limited
from above. An editor then offers only what works, and `ty` reports the rest:

| Quantity | Views |
| --- | --- |
| Flow, power | itself, `always()`, `mean`, `total`, `rate()`, `change()` |
| Storage | itself, `at(t)`, `rate()`, `change()` |
| Level | as storage, and `range(every=)` |
| `lake.level - sea.level` | a head, which may be limited `when` a unit runs or starts |
| Gate opening, open gates, running | itself |

**Three objects separate what changes at different times.** A `Problem` is the
watercourse with its limits and never changes; `with_limits` returns another
one. A forecast is a table. A `State` is the past. A rolling horizon is
therefore a loop over `solve` and `state_at`, without hidden updates.

**Time is calendar time.** Durations have units (`"45m"`, `timedelta`); types
reject a bare number. `every="1d"` follows midnight in the time zone of the
forecast, also on the 23-hour day in spring. A period that is only partly inside the
horizon is an error unless `partial="clip"` or `"drop"` says otherwise.

## Alternatives

Three rivals were sketched as typed stubs and given the same ten mistakes, such
as a misspelt name, a lower bound on a range, or a priced limit that the solver
cannot price. The count is how many `ty` reports before the program runs. These
sketches were ours, so take the counts as an indication.

| Design | Found | Why not |
| --- | --- | --- |
| Rust structures mirrored as dataclasses, objects linked by name | 2 of 10 | Verbose, and every name is an unchecked string. |
| cvxpy: one `Expression` class, `Problem(Maximize(...), constraints)` | 6 of 10 | Suggests that any convex expression is accepted. The core has fixed physical laws and one form of limit. |
| polars-like strings, `op.col("Station.power").mean("1d")` | 3 of 10 | Reads well, but nothing knows that a lake has no power. |
| **Typed quantities of components** | each equivalent is reported | Chosen. |

Taken from cvxpy: comparisons that make limits, a list of them, and a problem
that is solved more than once. Left out: `Maximize`, because the objective is
always income; `Parameter` and `.value`, because solving should not change the
model that was solved. Also rejected on paper: `lake >> station >> sea`, which
cannot name the river of an outfall; a network with `add(...)`, which can be
incomplete at any time; and tables of components, which lose types.

## Choices worth questioning

- `==` between a quantity and data makes a limit, and between two quantities it
  compares them, so that quantities can be dictionary keys.
- Known data stand on the right: `station.power <= pl.col("x")`. The other order
  is a `TypeError`, since polars would claim the comparison.
- `-20 <= flow <= 20` cannot work in Python, which would drop one side. It is an
  error for `ty` and when run; use `flow.between(-20, 20)`.
- An `Expr` on the forecast is stored in the problem unevaluated, and
  `problem.columns` lists the columns it needs.

## Checks

- The limits in the [user guide](guide.md#limits), written in Python, give the
  same JSON, and `examples/cascade.py` gives the case in
  `examples/data/cascade.json` and the same income as the Rust example.
- `tests/typing_mistakes.py` holds 25 wrong lines that `ty` must reject. The
  whole package passes with every `ty` rule set to an error.
- Three rolled horizons balance water, and `state_at` keeps what the core's own
  `restart_case` keeps.

## Structure

The Python layer writes a `ScheduleCase` as JSON and reads trajectories by
name. The Rust module `_native` has three functions, `solve`, `simulate` and
`circle`, and one class, `Solution`. Writing a case of 672 intervals takes
about 20 ms. The interpreter lock is released during a solve, so threads can
solve in parallel.

## Known limits

- After Ctrl-C the `KeyboardInterrupt` comes at once, but the solver thread runs
  until its time limit, since the core cannot be cancelled.
- A limit that looks back on river arrivals needs the past arrivals in the state,
  although they follow from the past releases.
- Not yet in Python: reserves, water values that depend on price or inflow, saving
  a schedule, and progress during a solve.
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
6. **Errors that name the limit or object as data**, not only in the message.
