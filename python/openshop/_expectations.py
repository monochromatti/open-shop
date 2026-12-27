"""What a case expects, on its clock."""

from __future__ import annotations

import bisect
from collections.abc import Mapping, Sequence
from itertools import pairwise
from typing import cast

from ._clock import Clock, Time
from ._errors import InputError, about
from .expected import Data, Dated, Expected, Held, held
from .tables import Series


class Expectations:
    """Expected values as steps, and the intervals between decisions."""

    def __init__(self, times: Sequence[Time], end: Time, values: Mapping[Expected, Dated]) -> None:
        self.clock = Clock.starting(times[0])
        self.starts = tuple(self.clock.hours(t) for t in times)
        self.end = self.clock.hours(end)
        self.grid = [*self.starts, self.end]
        self._values: dict[Expected, Held] = {}
        for key, numbers in values.items():
            with about(key):
                self._values[key] = self._on_grid(held(numbers, self.clock))

    def __getitem__(self, data: Expected) -> Series[Time]:
        """Mean in each interval."""
        windows = list(pairwise(self.grid))
        known = self.held(data)
        means = [known.mean(a, b) for a, b in windows]
        found = [(w, v) for w, v in zip(windows, means, strict=True) if v is not None]
        return Series(
            tuple(self.clock.time(a) for (a, _), _ in found),
            tuple(self.clock.time(b) for (_, b), _ in found),
            tuple(v for _, v in found),
        )

    def held(self, data: Data) -> Held:
        """Known data as steps over time."""
        if isinstance(data, Expected):
            if data in self._values:
                return self._values[data]
            if data._default is None:
                raise InputError(f"the case does not expect {data!r}")
            return self._on_grid(held(data._default, self.clock))
        return self._on_grid(held(cast(Dated, data), self.clock))

    def _on_grid(self, known: Held) -> Held:
        """Refuse values that change while decisions cannot."""
        for t in known.times:
            if not self.grid[0] < t < self.end or t in self.grid:
                continue
            k = bisect.bisect(self.grid, t)
            a, b = self.clock.time(self.grid[k - 1]), self.clock.time(self.grid[k])
            raise InputError(
                f"it changes at {self.clock.time(t)}, within the interval from {a} to {b}: "
                "take its mean in each interval, or make the case with shorter steps, every="
            )
        return known
