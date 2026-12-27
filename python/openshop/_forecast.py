"""What a case expects, on its clock."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from datetime import datetime
from itertools import pairwise
from typing import cast

from ._clock import Clock, Time
from ._errors import InputError
from .expected import Data, Dated, Expected, Held, Negative, held
from .tables import Series


class Forecast:
    """Expected values as steps, and the intervals between decisions."""

    def __init__(self, times: Sequence[Time], end: Time, values: Mapping[Expected, Dated]) -> None:
        first = times[0]
        self._clock = Clock(first if isinstance(first, datetime) else None)
        self._starts = tuple(self._clock.hours(t) for t in times)
        self._end = self._clock.hours(end)
        self._values: dict[Expected, Held] = {}
        for key, numbers in values.items():
            try:
                self._values[key] = held(numbers, self._clock)
            except InputError as error:
                raise InputError(f"{key!r}: {error}") from None

    def __getitem__(self, data: Expected) -> Series:
        """Mean in each interval."""
        windows = list(pairwise(self._grid))
        known = self._held(data)
        means = [known.mean(a, b) for a, b in windows]
        found = [(w, v) for w, v in zip(windows, means, strict=True) if v is not None]
        return Series(
            tuple(self._clock.time(a) for (a, _), _ in found),
            tuple(self._clock.time(b) for (_, b), _ in found),
            tuple(v for _, v in found),
        )

    @property
    def _grid(self) -> list[float]:
        return [*self._starts, self._end]

    def _held(self, data: Data) -> Held:
        """Known data as steps over time."""
        if isinstance(data, Negative):
            return self._held(data.positive).scaled(-1.0)
        if isinstance(data, Expected):
            if data in self._values:
                return self._values[data]
            if data._default is None:
                raise InputError(f"the case does not expect {data!r}")
            return held(data._default, self._clock)
        return held(cast(Dated, data), self._clock)
