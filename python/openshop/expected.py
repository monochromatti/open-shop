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
from datetime import UTC, datetime
from itertools import pairwise
from numbers import Real
from typing import Literal, Protocol, cast

from ._clock import Clock, Time, moment
from ._errors import InputError
from .tables import Series


class Column(Protocol):
    """Numbers in order: a list, a `Series`, a NumPy array or a column of any table.

    `None` and not-a-number mean that a value is missing, which is an error.
    """

    def __len__(self) -> int: ...
    def __iter__(self) -> Iterator[float | None]: ...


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
* a `Series`, or one of pandas with dates as its index, is placed by its times. What
  a case expects must be known until its end, which such a series can tell;
* any other column has one value for each interval of the case.

A missing value is an error. In a limit, `math.inf` says that nothing is limited.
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
    if isinstance(data, (int, float)):
        return -data
    if isinstance(data, Mapping):
        return cast(Data, {t: -v for t, v in data.items()})
    if (known := dated(data)) is not None:
        return {t: -v for t, v in known.items()}
    return [None if v is None else -v for v in cast(Column, data)]


def dated(values: Values) -> dict[Time, float] | None:
    """Values that have times of their own: a mapping, or a series with dates."""
    if isinstance(values, Mapping):
        return dict(cast(Mapping[Time, float], values))
    if isinstance(values, Series):
        return dict(zip(values.times, values, strict=True))
    # Lists have a method of this name.
    index = getattr(values, "index", None)
    if not isinstance(index, Iterable):
        return None
    times = [moment(t) for t in index if isinstance(t, datetime)]
    column = list(cast(Column, values))
    if len(times) != len(column):
        return None
    return {t: math.nan if v is None else float(v) for t, v in zip(times, column, strict=True)}


def anchored(data: Data, times: Sequence[Time], end: Time) -> Data:
    """Data that no longer depend on the intervals of a case."""
    if isinstance(data, (Expected, Series)):
        return data
    if isinstance(data, Real):
        return float(data)
    if isinstance(data, str) or not isinstance(data, Iterable):
        raise InputError(f"{data!r} is not a number, a column or a mapping from times to values")
    if (known := dated(data)) is not None:
        return known if isinstance(data, Mapping) else _until_the_next(known)
    column = list(cast(Column, data))
    if len(column) != len(times):
        raise InputError(f"{len(column)} values for {len(times)} intervals")
    values = tuple(math.nan if v is None else float(v) for v in column)
    return Series(tuple(times), (*times[1:], end), values)


def _until_the_next(known: Mapping[Time, float]) -> Dated:
    """A dated series, whose last value lasts as long as the one before it."""
    dates = [t for t in known if isinstance(t, datetime)]
    if len(dates) < 2 or len({t.tzinfo is None for t in dates}) > 1:
        return known
    # In a time zone, a day in which clocks change must not change the length.
    ordered = sorted(t if t.tzinfo is None else t.astimezone(UTC) for t in dates)
    end = 2 * (ordered[-1] - ordered[-2]) + ordered[-2]
    times = sorted(dates, key=lambda t: t if t.tzinfo is None else t.astimezone(UTC))
    return Series(tuple(times), (*times[1:], end), tuple(known[t] for t in times))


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

    def since(self, start: float) -> Held:
        """The same values on a clock that begins `start` hours later."""
        return Held(tuple(t - start for t in self.times), self.values)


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


def held(values: Values, clock: Clock) -> Held:
    """Numbers over time as steps. A column without times must be `anchored` first."""
    if isinstance(values, Real):
        return Held((-math.inf,), (_known(float(values), "the value"),))
    known = dated(values)
    if known is None:
        raise InputError("values over time need their times, {time: value}")
    if not known:
        raise InputError("there are no values")
    given = {clock.hours(t): (t, v) for t, v in known.items()}
    return steps({h: _known(v, f"the value at {t}") for h, (t, v) in given.items()})


def _known(value: float | None, what: str) -> float:
    if value is None or math.isnan(value):
        raise InputError(f"{what} is missing: fill it, or use math.inf where nothing is limited")
    return float(value)


def brief(data: Data) -> str:
    """Known data in a few characters."""
    if isinstance(data, Real):
        return f"{float(data):g}"
    if isinstance(data, Expected):
        return repr(data)
    known = dated(data)
    column = list(known.values()) if known is not None else [*cast(Column, data)]
    found = [v for v in column if v is not None and not math.isnan(v)]
    if not found:
        return "nothing"
    low, high = min(found), max(found)
    return f"{low:g}" if low == high else f"{low:g} to {high:g}"
