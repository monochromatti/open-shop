"""What is expected: prices, inflows and other values over time that no schedule decides.

`Case.expect` takes them by quantity:

```python
case.expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.009})
```

They may also stand in a limit, as in `river.flow >= lake.inflow`.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from datetime import date, datetime
from itertools import pairwise
from numbers import Integral, Real
from typing import Literal, Protocol, cast

from ._clock import HOUR, Clock, Time, instant, moment
from ._errors import InputError
from .tables import Series

A_YEAR = 8760.0
"""Hours for which a constant past reaches back."""


class Column(Protocol):
    """Numbers in order: a list, a `Series`, a NumPy array or a column of any table.

    `None` and not-a-number mean that a value is missing, which is an error.
    """

    def __len__(self) -> int: ...
    def __iter__(self) -> Iterator[float | None]: ...


class DatedColumn(Protocol):
    """A column with an index of dates, such as a series of pandas."""

    def __len__(self) -> int: ...
    def __iter__(self) -> Iterator[float | None]: ...
    @property
    def index(self) -> Iterable[object]: ...


# The key of a mapping is invariant, so each kind of time has its own alternative.
type Steps = (
    Mapping[datetime, float] | Mapping[float, float] | Mapping[int, float] | Mapping[Time, float]
)
"""Values that each hold from their time on, such as `{0.0: 4.0, 12.0: 6.0}`."""

type Dated = float | Steps | Series
"""A constant, or values with times of their own."""

type Values = Dated | Column
"""Numbers over time.

* a number is constant;
* a mapping `{time: value}` holds each value from its time on;
* a `Series`, or one of pandas with dates as its index, is placed by its times. It must
  cover the case without a gap, since a missing row says nothing;
* any other column has one value for each interval of the case.

A missing value is an error. In an upper limit `math.inf`, and in a lower one
`-math.inf`, says that nothing is limited.
"""


class Expected:
    """A quantity that comes from outside, over time. Those with one label are the same."""

    def __init__(self, label: str, default: Dated | None = None) -> None:
        self._label = label
        self._default = default
        """What holds if a case says nothing."""

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Expected) and self._label == other._label

    def __hash__(self) -> int:
        return hash(self._label)

    def __repr__(self) -> str:
        return self._label


PRICE = Expected("price")
"""Price of electricity, currency/MWh."""


class Inflow(Expected):
    """Natural inflow to a reservoir or river, m³/s."""

    def __init__(self, name: str, group: Literal["reservoir", "river"]) -> None:
        super().__init__(f"{name}.inflow", 0.0 if group == "river" else None)
        self._owner = (group, name)


@dataclass(frozen=True, repr=False)
class Worth:
    """What a m³ in a reservoir or river is worth after the case, currency."""

    group: Literal["reservoir", "river"]
    name: str

    def __repr__(self) -> str:
        return f"{self.name}.water_value"


@dataclass(frozen=True)
class FutureIncome:
    """Income after the case, as a function of the water that is left."""

    def __repr__(self) -> str:
        return "future_income"


type Data = Values | Expected
"""What a quantity can be compared with."""


class Negative(Expected):
    """The other bound where a limit counts up and down."""

    def __init__(self, positive: Expected) -> None:
        super().__init__(f"-{positive!r}")
        self.positive = positive


def is_data(value: object) -> bool:
    """Whether a value has the form of `Data`."""
    return isinstance(value, (Real, Expected, Iterable)) and not isinstance(value, str)


def negative(data: Data) -> Data:
    if isinstance(data, Expected):
        return Negative(data)
    if isinstance(data, Real):
        return -float(data)
    if (known := points(data)) is None:
        return [-number(v) for v in cast(Column, data)]
    if isinstance(data, Mapping):
        return cast(Data, {t: -v for t, v in known})
    series = data if isinstance(data, Series) else _dated_rows(known)
    return Series(series.times, series.ends, tuple(-v for v in series.values))


def number(value: object) -> float:
    """A value of any library. One that is missing is not-a-number."""
    if value is None or type(value).__name__ == "NAType":  # `pandas.NA`
        return math.nan
    try:
        return float(cast(float, value))
    except (TypeError, ValueError):
        raise InputError(f"{value!r} is not a number") from None


def points(values: Values | DatedColumn) -> list[tuple[Time, float]] | None:
    """Values that have times of their own, or `None` for a column without them.

    These are pairs and not a mapping, since the two hours that a clock repeats in
    autumn are equal as keys.
    """
    if isinstance(values, Mapping):
        return [(t, number(v)) for t, v in cast(Mapping[Time, float], values).items()]
    if isinstance(values, Series):
        return list(zip(values.times, values, strict=True))
    if not isinstance(values, Iterable) or (labels := _index(values)) is None:
        return None
    return [(moment(t), number(v)) for t, v in zip(labels, values, strict=True)]


def _index(column: Iterable[object]) -> list[date] | None:
    """The dates of a pandas series. Rows that are only counted have none."""
    index = getattr(column, "index", None)  # Lists have a method of this name.
    if not isinstance(index, Iterable):
        return None
    labels = list(index)
    if all(isinstance(t, date) for t in labels):
        return cast("list[date]", labels)
    if all(isinstance(t, Integral) for t in labels):
        rows = [int(cast(int, t)) for t in labels]
        if rows == list(range(rows[0], rows[0] + len(rows))):
            return None
        raise InputError("the rows of a series are out of order, or some are missing")
    kind = type(labels[0]).__name__
    raise InputError(f"the index of a series holds {kind}, not times: convert it, or give a list")


def anchored(data: Data, times: Sequence[Time], end: Time) -> Data:
    """Data that no longer depend on the intervals of a case."""
    if isinstance(data, (Expected, Series)):
        return data
    if isinstance(data, Real):
        return float(data)
    if isinstance(data, str) or not isinstance(data, Iterable):
        raise InputError(f"{data!r} is not a number, a column or a mapping from times to values")
    if (known := points(data)) is not None:
        return cast(Data, dict(known)) if isinstance(data, Mapping) else _dated_rows(known)
    column = [number(v) for v in cast(Column, data)]
    if len(column) != len(times):
        raise InputError(f"{len(column)} values for {len(times)} intervals")
    return Series(tuple(times), (*times[1:], end), tuple(column))


def _dated_rows(known: Sequence[tuple[Time, float]]) -> Series:
    """A dated series, each value of which lasts until the next row.

    The last one lasts as long as the one before it. Where a step is longer than those
    around it, rows are missing, and the value before them lasts as long as usual.
    """
    rows = sorted(cast("Sequence[tuple[datetime, float]]", known), key=lambda row: instant(row[0]))
    if len(rows) < 2:
        raise InputError(
            f"a series with {len(rows)} dates does not say how long its value lasts: "
            "give a number, or a mapping {time: value}"
        )
    dates = [t for t, _ in rows]
    steps = [(instant(b) - instant(a)) / HOUR for a, b in pairwise(dates)]
    if 0 in steps:
        raise InputError(f"there are two values at {dates[steps.index(0)]}")
    ends: list[Time] = list(dates[1:])
    for k, step in enumerate(steps):
        finer = [min(s) for s in (steps[:k], steps[k + 1 :]) if s]
        if k in (0, len(steps) - 1):  # At the edge there is one neighbour to compare with.
            finer = [steps[1] if k == 0 else steps[k - 1]] if len(steps) > 1 else []
        if finer and all(step > 1.5 * usual for usual in finer):
            steps[k] = max(finer)
            ends[k] = Clock(dates[k]).time(steps[k])
    # In a time zone, a day has 23 or 25 hours when clocks change.
    wall = dates[-1].replace(tzinfo=None) - dates[-2].replace(tzinfo=None)
    whole_days = wall.seconds == 0 and dates[-1] == ends[-1]
    last = dates[-1] + wall if whole_days else Clock(dates[-1]).time(steps[-1])
    return Series(tuple(dates), (*ends, last), tuple(v for _, v in rows))


def by_hour(values: Dated | DatedColumn, clock: Clock) -> dict[float, float]:
    """Values with times of their own, in order of time."""
    found: dict[float, float] = {}
    for time, value in points(values) or []:
        hour = clock.hours(time)
        if hour in found:
            raise InputError(f"there are two values at {time}")
        found[hour] = value
    return {hour: found[hour] for hour in sorted(found)}


@dataclass(frozen=True)
class Held:
    """Values that each hold from their time in hours until the next one."""

    times: tuple[float, ...]
    values: tuple[float, ...]

    @property
    def constant(self) -> bool:
        return self.times == (-math.inf,)

    def at(self, time: float) -> float | None:
        known = [v for t, v in zip(self.times, self.values, strict=True) if t <= time]
        return known[-1] if known else None

    def mean(self, a: float, b: float) -> float | None:
        """Mean from a to b, if known from a on."""
        edges = [a, *(t for t in self.times if a < t < b), b]
        parts = [(self.at(s), t - s) for s, t in pairwise(edges)]
        if parts[0][0] is None:
            return None
        return math.fsum(v * h for v, h in parts if v is not None) / (b - a)

    def json(self) -> float | dict[str, tuple[float | None, ...]]:
        """JSON has no infinity. In a limit, `null` says that nothing is limited."""
        if self.constant:
            return self.values[0]
        values = tuple(None if math.isinf(v) else v for v in self.values)
        return {"times": self.times, "values": values}

    def per_hour(self, edges: Sequence[float]) -> Held:
        """Spread an amount in each period evenly over the period."""
        lengths = [b - a for a, b in pairwise(edges)]
        if all(math.isclose(h, lengths[0]) for h in lengths):
            return Held(self.times, tuple(v / lengths[0] for v in self.values))
        rates: dict[float, float] = {}
        for a, b in pairwise(edges):
            for t in sorted({a, *(t for t in self.times if a < t < b)}):
                if (amount := self.at(t)) is not None:
                    rates[t] = amount / (b - a)
        return steps(rates)

    def scaled(self, factor: float) -> Held:
        return Held(self.times, tuple(factor * v for v in self.values))

    def from_long_ago(self, start: float) -> Held:
        """Values known at `start`, of which the first held also before it."""
        if self.times[0] > start:
            return self
        return Held((min(self.times[0], start - A_YEAR), *self.times[1:]), self.values)

    def changes_between(self, a: float, b: float) -> bool:
        return any(a < t < b for t in self.times)


def steps(values: Mapping[float, float]) -> Held:
    """Drop the times at which nothing changes."""
    times = sorted(values)
    kept = [t for i, t in enumerate(times) if i == 0 or values[t] != values[times[i - 1]]]
    return Held(tuple(kept), tuple(values[t] for t in kept))


def total(terms: Sequence[Held]) -> Held:
    """Sum of values that change at different times, from when all are known."""
    first = max(term.times[0] for term in terms)
    times = sorted({first, *(t for term in terms for t in term.times if t > first)})
    return steps({t: math.fsum(term.at(t) or 0.0 for term in terms) for t in times})


def held(values: Dated, clock: Clock) -> Held:
    """Numbers over time as steps."""
    if isinstance(values, Real):
        return Held((-math.inf,), (_known(float(values), "the value"),))
    known = by_hour(values, clock)
    if not known:
        raise InputError("there are no values")
    return steps({h: _known(v, f"the value at {clock.time(h)}") for h, v in known.items()})


def _known(value: float, what: str) -> float:
    if math.isnan(value):
        raise InputError(
            f"{what} is missing: fill it, or, where nothing is limited, use math.inf in an "
            "upper limit and -math.inf in a lower one"
        )
    return value


def brief(data: Data) -> str:
    """Known data in a few characters."""
    if isinstance(data, Real):
        return f"{float(data):g}"
    if isinstance(data, Expected):
        return repr(data)
    known = points(data)
    column = [v for _, v in known] if known is not None else map(number, cast(Column, data))
    found = [v for v in column if not math.isnan(v)]
    if not found:
        return "nothing"
    low, high = min(found), max(found)
    return f"{low:g}" if low == high else f"{low:g} to {high:g}"
