"""Known data: values over time, and the calendar that places them on a clock.

A forecast is a table with a column `time`. Each row holds from its time until
the next one, and the rows are the intervals between which decisions can change.
The core counts hours from the first row; everything before that is history.
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime, timedelta
from itertools import pairwise
from typing import Protocol, cast

import polars as pl

from ._errors import InputError


class Array(Protocol):
    """One-dimensional array, such as `numpy.ndarray`."""

    def __array__(self) -> object: ...
    def tolist(self) -> list[float]: ...


type Time = datetime | float
"""A moment: a `datetime`, or hours if the `time` column holds numbers."""

type Duration = timedelta | str
"""A length of time, such as `"45m"`, `"1d12h"` or a `timedelta`."""

# The key of a mapping is invariant, so each kind of time has its own alternative.
type Steps = Mapping[datetime, float] | Mapping[float, float] | Mapping[int, float]
"""Values that each hold from their time on, such as `{0.0: 4.0, 12.0: 6.0}`."""

type Data = float | Sequence[float] | Steps | Array | pl.Series | pl.Expr
"""A known value over time.

* a number is constant;
* a sequence, array or `pl.Series` has one value for each row of the forecast;
* a mapping `{time: value}` holds each value from its time on;
* a `pl.Expr` is evaluated on the forecast.
"""

type Json = float | str | bool | Sequence[Json] | Mapping[str, Json] | None

_UNITS = {
    "w": 604800.0,
    "d": 86400.0,
    "h": 3600.0,
    "m": 60.0,
    "s": 1.0,
    "ms": 1e-3,
    "us": 1e-6,
}
_DURATION = re.compile(r"(\d+)(ms|us|[wdhms])")


def seconds(duration: Duration) -> float:
    if isinstance(duration, timedelta):
        return duration.total_seconds()
    parts = _DURATION.findall(duration)
    if not parts or "".join(n + unit for n, unit in parts) != duration:
        raise InputError(f"{duration!r} is not a length of time such as '45m' or '1d12h'")
    return math.fsum(int(n) * _UNITS[unit] for n, unit in parts)


def hours(duration: Duration) -> float:
    return seconds(duration) / 3600


def text(duration: Duration) -> str:
    """The form that polars reads."""
    if isinstance(duration, str):
        return duration
    return f"{duration // timedelta(microseconds=1)}us"


_EPOCH = datetime(1970, 1, 1, tzinfo=UTC)


@dataclass(frozen=True)
class Clock:
    """Hours since `origin`. A clock without an origin counts plain numbers."""

    origin: datetime | None = None
    zone: str | None = None

    def hours(self, time: Time) -> float:
        if isinstance(time, datetime):
            if self.origin is None:
                raise InputError(f"{time} is a date, but the forecast counts time in hours")
            if (time.tzinfo is None) != (self.origin.tzinfo is None):
                raise InputError(
                    f"{time} and the forecast must both have a time zone, or neither of them"
                )
            # Differences between wall clocks in one zone ignore daylight saving.
            return (_instant(time) - _instant(self.origin)) / timedelta(hours=1)
        if self.origin is not None:
            raise InputError(f"{time} is a number, but the forecast has dates")
        return float(time)

    def series(self, name: str, times: Sequence[float]) -> pl.Series:
        if self.origin is None:
            return pl.Series(name, times, dtype=pl.Float64)
        start = (_instant(self.origin) - _EPOCH) // timedelta(microseconds=1)
        moments = [start + round(t * 3.6e9) for t in times]
        utc = pl.Series(name, moments, dtype=pl.Int64).cast(pl.Datetime("us"))
        if self.zone is None:
            return utc
        return utc.dt.replace_time_zone("UTC").dt.convert_time_zone(self.zone)

    def time(self, hour: float) -> Time:
        return cast(Time, self.series("time", [hour])[0])

    def periods(self, every: Duration, start: float, end: float) -> list[float]:
        """Edges of the calendar periods that cover the time from start to end."""
        if self.origin is None:
            step = hours(every)
            first, last = math.floor(start / step), math.ceil(end / step)
            return [k * step for k in range(first, last + 1)]
        step = text(every)
        first = self.series("time", [start]).dt.truncate(step)
        edges = [self.hours(first[0])]
        while edges[-1] < end:
            first = first.dt.offset_by(step)
            edges.append(self.hours(first[0]))
        return edges


def _instant(time: datetime) -> datetime:
    return time.replace(tzinfo=UTC) if time.tzinfo is None else time.astimezone(UTC)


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

    def json(self) -> Json:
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


def steps(values: Mapping[float, float]) -> Held:
    """Drop the times at which nothing changes."""
    times = sorted(values)
    kept = [t for i, t in enumerate(times) if i == 0 or values[t] != values[times[i - 1]]]
    return Held(tuple(kept), tuple(values[t] for t in kept))


@dataclass(frozen=True)
class Table:
    """A forecast or a record of the past, with its times on a clock."""

    frame: pl.DataFrame
    clock: Clock
    times: tuple[float, ...]

    @classmethod
    def read(cls, data: pl.DataFrame | Mapping[str, object], clock: Clock | None = None) -> Table:
        frame = data if isinstance(data, pl.DataFrame) else pl.DataFrame(dict(data))
        if "time" not in frame.columns or frame.is_empty():
            raise InputError("a table over time needs rows and a column named 'time'")
        column = frame["time"]
        if column.dtype == pl.Date:
            column = column.cast(pl.Datetime("us"))
        if column.dtype.is_numeric():
            times = [float(t) for t in column]
            clock = clock or Clock()
        elif isinstance(column.dtype, pl.Datetime):
            clock = clock or Clock(column[0], column.dtype.time_zone)
            times = [clock.hours(t) for t in column]
        else:
            raise InputError(f"the column 'time' holds {column.dtype}, not dates or hours")
        if any(b <= a for a, b in pairwise(times)):
            raise InputError("the column 'time' must increase from row to row")
        return cls(frame.with_columns(column.alias("time")), clock, tuple(times))

    def held(self, data: Data) -> Held:
        """Known data as steps over time."""
        if isinstance(data, (int, float)):
            return Held((-math.inf,), (float(data),))
        if isinstance(data, Mapping):
            if not data:
                raise InputError("a mapping from times to values needs at least one time")
            return steps({self.clock.hours(t): float(v) for t, v in data.items()})
        rows = self._rows(data)
        if len(rows) == 1 and isinstance(data, pl.Expr):
            return self.held(_finite(rows[0], "value"))
        if len(rows) != len(self.times):
            raise InputError(f"{len(rows)} values for {len(self.times)} rows of the table")
        # A limit may begin later than the forecast. It cannot pause.
        first = next((i for i, v in enumerate(rows) if v is not None), len(rows))
        if first == len(rows):
            raise InputError("all values are missing")
        found = zip(self.times[first:], rows[first:], strict=True)
        return steps({t: _finite(v, f"value at {self.clock.time(t)}") for t, v in found})

    def _rows(self, data: Sequence[float] | Array | pl.Series | pl.Expr) -> list[float | None]:
        if isinstance(data, pl.Expr):
            missing = [c for c in data.meta.root_names() if c not in self.frame.columns]
            if missing:
                raise InputError(
                    f"no column {', '.join(missing)} among {', '.join(self.frame.columns)}"
                )
            data = self.frame.select(data.alias("value"))["value"]
        elif not isinstance(data, (pl.Series, Sequence)):
            data = data.tolist()
        values = pl.Series("value", data).cast(pl.Float64)
        return cast(list[float | None], values.to_list())


def _finite(value: float | None, what: str) -> float:
    if value is None or not math.isfinite(value):
        raise InputError(f"{what} is missing or not finite")
    return value


def scale(data: Data, factor: float) -> Data:
    """Known data times a number."""
    if isinstance(data, (int, float)):
        return factor * data
    if isinstance(data, Mapping):
        return cast(Data, {t: factor * v for t, v in data.items()})
    if isinstance(data, (pl.Expr, pl.Series)):
        return data * factor
    rows = cast(Sequence[float], data if isinstance(data, Sequence) else data.tolist())
    return [factor * v for v in rows]
