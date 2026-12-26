"""Known data: numbers over time, and inputs whose numbers a forecast gives.

```python
spot = Input("spot")
valley = Watercourse([station], price=spot - 3, limits=[station.power <= cap])
valley.solve(Forecast(times, {spot: prices, cap: 40.0, lake.inflow: inflow}), state)
```
"""

from __future__ import annotations

import math
import operator
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime
from itertools import pairwise
from numbers import Real
from typing import Literal, Protocol, cast

from ._clock import Clock, Time
from ._errors import InputError
from ._names import Named
from .tables import Series


class Column(Protocol):
    """Numbers in order: a list, a `Series`, a NumPy array or a column of any table.

    `None` and not-a-number mean that a value is missing.
    """

    def __len__(self) -> int: ...
    def __iter__(self) -> Iterator[float | None]: ...


# The key of a mapping is invariant, so each kind of time has its own alternative.
type Steps = (
    Mapping[datetime, float] | Mapping[float, float] | Mapping[int, float] | Mapping[Time, float]
)
"""Values that each hold from their time on, such as `{0.0: 4.0, 12.0: 6.0}`."""

type Values = float | Column | Steps
"""Numbers over time.

* a number is constant;
* a `Series` keeps its own times, and each value holds until the next;
* any other column has one value for each time of the forecast;
* a mapping `{time: value}` holds each value from its time on.
"""


class Known:
    """A value over time that is known before the solve, such as `0.9 * spot - 3`."""

    # An array on the left would otherwise take each of its elements by itself.
    __array_ufunc__ = None

    def __add__(self, other: Known | float) -> Known:
        return _combine("+", operator.add, self, other)

    def __radd__(self, other: float) -> Known:
        return _combine("+", operator.add, other, self)

    def __sub__(self, other: Known | float) -> Known:
        return _combine("-", operator.sub, self, other)

    def __rsub__(self, other: float) -> Known:
        return _combine("-", operator.sub, other, self)

    def __mul__(self, other: Known | float) -> Known:
        return _combine("*", operator.mul, self, other)

    def __rmul__(self, other: float) -> Known:
        return _combine("*", operator.mul, other, self)

    def __truediv__(self, other: Known | float) -> Known:
        return _combine("/", operator.truediv, self, other)

    def __rtruediv__(self, other: float) -> Known:
        return _combine("/", operator.truediv, other, self)

    def __neg__(self) -> Known:
        return -1.0 * self


class Input(Named, Known):
    """A value that each forecast gives anew, such as a price. Inputs of one name are the same."""

    def __init__(self, name: str | None = None) -> None:
        super().__init__(name)

    def __eq__(self, other: object) -> bool:
        return repr(self) == repr(other) if isinstance(other, Input) else NotImplemented

    def __hash__(self) -> int:
        return hash(repr(self))

    def __repr__(self) -> str:
        return self.name


class Inflow(Input):
    """Natural inflow to a reservoir or river, m³/s."""

    def __init__(self, name: str, group: Literal["reservoir", "river"]) -> None:
        super().__init__(name)
        self.group = group

    def __repr__(self) -> str:
        return f"{self.name}.inflow"


type Data = Values | Known
"""Known data: numbers over time, or an expression of inputs."""

type _Operation = Callable[[float, float], float]


@dataclass(frozen=True, eq=False, repr=False)
class _Combined(Known):
    symbol: str
    operation: _Operation
    left: Known | float
    right: Known | float

    def __repr__(self) -> str:
        return f"{_term(self.left)} {self.symbol} {_term(self.right)}"


def _term(data: Known | float) -> str:
    if isinstance(data, Known):
        return f"({data!r})" if isinstance(data, _Combined) else repr(data)
    return f"{data:g}"


def _combine(
    symbol: str, operation: _Operation, left: Known | float, right: Known | float
) -> Known:
    if not all(isinstance(x, (Known, Real)) for x in (left, right)):
        return NotImplemented
    return _Combined(symbol, operation, left, right)


def is_data(value: object) -> bool:
    """Whether a value has the form of `Data`."""
    return isinstance(value, (Real, Known, Iterable)) and not isinstance(value, str)


def inputs(data: Data | None) -> set[Input]:
    """The inputs that known data refer to."""
    if isinstance(data, _Combined):
        return inputs(data.left) | inputs(data.right)
    return {data} if isinstance(data, Input) else set()


def negative(data: Data) -> Data:
    if isinstance(data, (int, float, Known)):
        return -data
    if isinstance(data, Mapping):
        return cast(Data, {t: -v for t, v in data.items()})
    if isinstance(data, Series):
        return Series(data.times, data.ends, tuple(-v for v in data))
    return [None if v is None else -v for v in cast(Column, data)]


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

    def json(self) -> float | dict[str, tuple[float, ...]]:
        if self.constant:
            return self.values[0]
        return {"times": self.times, "values": self.values}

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


def combined(operation: Callable[..., float], *terms: Held) -> Held:
    """An operation on values that change at different times, from when all are known."""
    found: dict[float, float] = {}
    for time in sorted({t for term in terms for t in term.times}):
        values = [v for term in terms if (v := term.at(time)) is not None]
        if len(values) == len(terms):
            try:
                found[time] = operation(*values)
            except ZeroDivisionError:
                raise InputError("a division by zero") from None
    if not found:
        raise InputError("the values are known at different times")
    return steps(found)


def held(values: Values, clock: Clock, rows: Sequence[float]) -> Held:
    """Numbers over time as steps. A plain column belongs to the times in `rows`."""
    if isinstance(values, (int, float, Real)):
        return Held((-math.inf,), (_finite(float(values), "the value"),))
    if isinstance(values, Mapping):
        if not values:
            raise InputError("a mapping from times to values needs at least one time")
        given = {clock.hours(t): (t, v) for t, v in cast(Mapping[Time, float], values).items()}
        return steps({h: _finite(v, f"the value at {t}") for h, (t, v) in given.items()})
    if isinstance(values, Series):
        return held(dict(zip(values.times, values, strict=True)), clock, rows)
    column = [None if v is None or math.isnan(v) else float(v) for v in values]
    if len(column) != len(rows):
        raise InputError(f"{len(column)} values for {len(rows)} times")
    # A limit may begin later than the forecast. It cannot pause.
    first = next((i for i, v in enumerate(column) if v is not None), len(column))
    if first == len(column):
        raise InputError("all values are missing")
    found = zip(rows[first:], column[first:], strict=True)
    return steps({h: _finite(v, f"the value at {clock.time(h)}") for h, v in found})


def _finite(value: float | None, what: str) -> float:
    if value is None or not math.isfinite(value):
        raise InputError(f"{what} is missing or not finite")
    return float(value)


def brief(data: Data) -> str:
    """Known data in a few characters."""
    if isinstance(data, (int, float)):
        return f"{data:g}"
    if isinstance(data, Known):
        return repr(data)
    if isinstance(data, Mapping):
        text = ", ".join(f"{t}: {v:g}" for t, v in data.items())
        return f"{{{text}}}" if len(text) <= 40 else f"{{{text[:36]}...}}"
    return f"[{len(cast(Column, data))} values]"
