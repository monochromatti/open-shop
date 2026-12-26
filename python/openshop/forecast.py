"""What is known about the time ahead."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from datetime import datetime
from itertools import pairwise
from typing import cast

from ._clock import Clock, Time, moment
from ._errors import InputError
from .inputs import Data, Held, Inflow, Input, Known, Values, _Combined, combined, held
from .tables import Series


class Forecast:
    """The intervals between decisions, and the values of inputs over time.

    ```python
    Forecast(times, {spot: prices, lake.inflow: 6.0, cap: {noon: 30.0}})
    ```

    Decisions can change at each of the times. A forecast never changes itself.
    Every reservoir needs an inflow. A river has none unless the forecast gives it.
    """

    def __init__[K: Input](
        self, times: Iterable[Time], values: Mapping[K, Values], *, end: Time | None = None
    ) -> None:
        """
        Args:
            times: When each interval begins: dates, or numbers of hours.
            values: Numbers for the inputs that a watercourse refers to.
            end: End of the last interval. By default, it is as long as the one before.
        """
        moments = [moment(t) for t in times]
        if not moments:
            raise InputError("a forecast needs at least one time")
        first = moments[0]
        self._clock = Clock(first if isinstance(first, datetime) else None)
        self._starts = tuple(self._clock.hours(t) for t in moments)
        if any(b <= a for a, b in pairwise(self._starts)):
            raise InputError("the times of a forecast must increase")
        self._rows = self._starts
        """Times to which a plain column refers. They may begin before the start."""
        if end is not None:
            self._end = self._clock.hours(end)
        elif len(moments) > 1:
            self._end = 2 * self._starts[-1] - self._starts[-2]
        else:
            raise InputError("a forecast of one interval needs its `end`")
        if self._end <= self._starts[-1]:
            raise InputError("a forecast must end after its last time")
        self._values: dict[Input, Held] = {}
        for key, numbers in values.items():
            if not isinstance(key, Input):
                raise InputError(f"a forecast gives values of inputs, not of {key!r}")
            try:
                self._values[key] = held(numbers, self._clock, self._rows)
            except InputError as error:
                raise InputError(f"{key!r}: {error}") from None

    @property
    def times(self) -> tuple[Time, ...]:
        """When each interval begins."""
        return tuple(self._clock.time(t) for t in self._starts)

    @property
    def end(self) -> Time:
        return self._clock.time(self._end)

    def __or__[K: Input](self, values: Mapping[K, Values]) -> Forecast:
        """The same forecast with other values, such as a scenario of prices."""
        changed = Forecast(self.times, values, end=self.end)
        return self._with(self._clock, self._starts, {**self._values, **changed._values})

    def __getitem__(self, data: Known) -> Series:
        """Mean of an input, or of an expression of inputs, in each interval."""
        windows = list(pairwise(self._grid))
        known = self._held(data)
        means = [known.mean(a, b) for a, b in windows]
        found = [(w, v) for w, v in zip(windows, means, strict=True) if v is not None]
        return Series(
            tuple(self._clock.time(a) for (a, _), _ in found),
            tuple(self._clock.time(b) for (_, b), _ in found),
            tuple(v for _, v in found),
        )

    def __repr__(self) -> str:
        names = ", ".join(map(repr, self._values))
        return f"Forecast({len(self._starts)} intervals, {self.times[0]} to {self.end}: {names})"

    @property
    def _grid(self) -> list[float]:
        return [*self._starts, self._end]

    def _with(
        self, clock: Clock, starts: tuple[float, ...], values: Mapping[Input, Held]
    ) -> Forecast:
        other = object.__new__(Forecast)
        other._clock, other._starts, other._end = clock, starts, self._end
        other._rows, other._values = self._rows, dict(values)
        return other

    def _since(self, time: Time) -> Forecast:
        """The part from a moment on. An interval that has begun is shortened."""
        start = self._clock.hours(time)
        if abs(start - self._starts[0]) < 1e-9:
            return self
        if not self._starts[0] < start < self._end:
            raise InputError(
                f"the state is from {time}, "
                f"but the forecast goes from {self.times[0]} to {self.end}"
            )
        starts = (start, *(t for t in self._starts if t > start + 1e-9))
        if self._clock.origin is None:
            return self._with(self._clock, starts, self._values)
        # The core counts hours from the start of the schedule.
        clock = Clock(cast(datetime, self._clock.time(start)))
        values = {key: known.since(start) for key, known in self._values.items()}
        later = self._with(clock, tuple(t - start for t in starts), values)
        later._end = self._end - start
        later._rows = tuple(t - start for t in self._rows)
        return later

    def _missing(self, needed: Iterable[Input]) -> list[Input]:
        optional = (i for i in needed if not (isinstance(i, Inflow) and i.group == "river"))
        return [i for i in optional if i not in self._values]

    def _held(self, data: Data) -> Held:
        """Known data as steps over time."""
        if isinstance(data, _Combined):
            return combined(data.operation, self._held(data.left), self._held(data.right))
        if isinstance(data, Input):
            if data in self._values:
                return self._values[data]
            if self._missing([data]):
                raise InputError(f"the forecast does not give {data!r}")
            return held(0.0, self._clock, self._rows)
        return held(cast(Values, data), self._clock, self._rows)
