# Design of the Python API

Why the [Python API](python-api.md) looks as it does, what it was compared with, and what
the core could do to make it simpler.

## Structure

The Python layer is plain Python without dependencies. It writes a `ScheduleCase` as
JSON and reads trajectories by name. The Rust module `_native` has four functions,
`solve`, `simulate`, `check` and `circle`, and one class, `Solution`. The interpreter
lock is released during a solve, so threads can solve in parallel.

Inside the package, as for a user, a quantity such as `unit.flow` is the name of a thing: it
is the key of what is observed and prescribed. `_core_case.py` is the only place that writes
the input of the core, except for the components, which each state their own settings.

A case and a schedule carry the type of their times, dates by default. The default of a type
parameter needs Python 3.13. `tests/typing_mistakes.py` holds lines that `ty` must reject,
and `tests/typing_uses.py` programs that it must accept.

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

## Proposed changes to the core

In order of value to Python:

1. **Separate the watercourse from what is observed and expected in `ScheduleCase`.**
   Python already does so. The core would then prepare the topology once for a
   rolling horizon.
2. **Cancellation.** Let `SolveOptions` carry a stop flag into `Deadline`, which
   already accepts one. A solve could then end at once after Ctrl-C, and it allows progress
   reports.
3. **`observe(schedule, quantity, measure, window)`.** Python repeats the means,
   changes and ranges that the core uses for limits. One definition is safer.
4. **Past arrivals from past releases**, computed by the river equations.
5. **Limits on reserves in the one form of `Limit`.** Requirements, maxima and
   shortfall prices would then be ordinary limits, with a price for each direction.
6. **Errors that name the limit or object as data**, not only in the message, also
   when no schedule is feasible.
