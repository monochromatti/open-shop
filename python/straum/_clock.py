"""Moments, lengths of time and calendar periods.

The core counts hours from the start of a schedule. A clock turns dates into such
hours and back, and finds the calendar periods between them.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterator
from dataclasses import dataclass
from datetime import UTC, date, datetime, timedelta, tzinfo
from numbers import Real
from typing import cast

from ._errors import InputError

type Time = datetime | float
"""A moment: a `datetime`, or hours if the case counts time in numbers."""

type Duration = timedelta | str
"""A length of time, such as `"45m"`, `"1d12h"` or a `timedelta`."""

_UNITS = {"w": 604800.0, "d": 86400.0, "h": 3600.0, "m": 60.0, "s": 1.0, "ms": 1e-3}
_DURATION = re.compile(r"(\d+)(ms|[wdhms])")
HOUR = timedelta(hours=1)
_DAY = 86400.0


def seconds(duration: Duration) -> float:
    if isinstance(duration, timedelta):
        return duration.total_seconds()
    if not isinstance(duration, str):
        raise InputError(f"{duration!r} is not a length of time: write '10s', '45m' or '1d12h'")
    parts = _DURATION.findall(duration)
    if not parts or "".join(n + unit for n, unit in parts) != duration:
        raise InputError(f"{duration!r} is not a length of time such as '45m' or '1d12h'")
    return math.fsum(int(n) * _UNITS[unit] for n, unit in parts)


def hours(duration: Duration) -> float:
    return seconds(duration) / 3600


def moment(value: object) -> Time:
    """A time from any library as a `datetime` or a number of hours."""
    if isinstance(value, datetime):
        # `pandas.Timestamp` is a datetime with arithmetic of its own.
        if value != value:  # `pandas.NaT`
            raise InputError("a time is missing")
        plain = getattr(value, "to_pydatetime", None)
        return cast(datetime, plain()) if plain is not None else value
    if isinstance(value, date):
        return datetime(value.year, value.month, value.day)
    if isinstance(value, Real):
        return float(value)
    if hasattr(value, "astype"):  # `numpy.datetime64`, in any unit
        value = value.astype("datetime64[us]").item()  # ty: ignore[not-callable]
        if isinstance(value, datetime):
            return value
    raise InputError(f"{value!r} is not a time: give a datetime or a number of hours")


def instant(time: datetime) -> datetime:
    """The time in UTC, in which hours that a clock repeats differ."""
    return time.replace(tzinfo=UTC) if time.tzinfo is None else time.astimezone(UTC)


@dataclass(frozen=True)
class Clock:
    """Hours since `origin`. A clock without an origin counts plain numbers."""

    origin: datetime | None = None

    @classmethod
    def starting(cls, time: Time) -> Clock:
        return cls(time if isinstance(time, datetime) else None)

    def hours(self, time: Time) -> float:
        time = moment(time)
        if isinstance(time, datetime):
            if self.origin is None:
                raise InputError(f"{time} is a date, but the case counts time in hours")
            if (time.tzinfo is None) != (self.origin.tzinfo is None):
                raise InputError(
                    f"{time} and the case must both have a time zone, or neither of them"
                )
            # Differences between wall clocks in one zone ignore daylight saving.
            return (instant(time) - instant(self.origin)) / HOUR
        if self.origin is not None:
            raise InputError(f"{time} is a number, but the case has dates")
        return time

    def time(self, hour: float) -> Time:
        if self.origin is None:
            return hour
        zone = self.origin.tzinfo
        utc = instant(self.origin) + timedelta(microseconds=round(hour * 3.6e9))
        return utc.replace(tzinfo=None) if zone is None else utc.astimezone(zone)

    def periods(self, every: Duration, start: float, end: float) -> list[float]:
        """Edges of the calendar periods that cover the time from start to end.

        Whole days begin at midnight, and weeks on Monday. Shorter periods divide
        the day by the clock on the wall.
        """
        if self.origin is None:
            step = hours(every)
            first, last = math.floor(start / step), math.ceil(end / step)
            return [k * step for k in range(first, last + 1)]
        length = seconds(every)
        if length <= 0 or (length % _DAY and _DAY % length):
            raise InputError(f"a calendar period divides the day or lasts whole days, not {every}")
        first = cast(datetime, self.time(start))
        edges: list[float] = []
        for edge in map(self.hours, _marks(first, length)):
            if edges and edge <= edges[-1]:
                continue
            if edge <= start:
                edges = [edge]
            else:
                edges.append(edge)
            if edge >= end:
                break
        return edges


def _marks(time: datetime, length: float) -> Iterator[datetime]:
    """Edges of calendar periods from some time before `time` on, without end."""
    days = max(1, round(length / _DAY))
    # Day 1 of the calendar was a Monday.
    ordinal = (time.toordinal() - 1) // days * days + 1
    zone: tzinfo | None = time.tzinfo
    within = max(1, round(_DAY / length))
    while True:
        midnight = datetime.fromordinal(ordinal)
        wall = [midnight + timedelta(seconds=k * length) for k in range(within)]
        marks = [w.replace(tzinfo=zone) for w in wall]
        if zone is not None and length <= 3600:
            # An hour that the clocks repeat in autumn has its own periods.
            marks = sorted((m.replace(fold=f) for m in marks for f in (0, 1)), key=instant)
        yield from marks
        ordinal += days


def times[T: (datetime, float)](start: T, end: T, *, every: Duration) -> tuple[T, ...]:
    """Times from `start` until before `end`.

    Whole days keep the time of day when clocks change. Shorter steps have equal length.

    ```python
    times(start, start + timedelta(days=7), every="1h")
    ```
    """
    length = seconds(every)
    if length <= 0:
        raise InputError("the step between times must be positive")
    found: list[T] = []
    if isinstance(start, datetime):
        a, b = cast(datetime, moment(start)), cast(datetime, moment(end))
        clock, step = Clock(a), timedelta(seconds=length)
        last = clock.hours(b)
        while True:
            k = len(found)
            time = a + k * step if length % _DAY == 0 else clock.time(k * length / 3600)
            if clock.hours(time) >= last:
                return tuple(found)
            found.append(cast(T, time))
    a, span = float(start), float(cast(float, end)) - float(start)
    count = math.ceil(span * 3600 / length - 1e-9)
    return tuple(cast(T, a + k * length / 3600) for k in range(count))
