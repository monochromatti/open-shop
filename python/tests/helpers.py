"""A small valley, a case of some hours in it, and what the core is told."""

import json
from collections.abc import Iterable, Iterator
from datetime import datetime, timedelta
from itertools import pairwise
from typing import Any, cast
from zoneinfo import ZoneInfo

import openshop as op
from openshop._clock import Clock

OSLO = ZoneInfo("Europe/Oslo")
START = datetime(2026, 1, 1)


def hour(h: float) -> datetime:
    return START + timedelta(hours=h)


lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0}, name="Lake")
sea = op.Boundary(level=20.0, name="Sea")
g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="G1")
g1 = g1.start_cost(50)
station = op.Plant(lake, sea, [g1], name="Station")
bypass = op.River(lake, sea, capacity=10, name="Bypass").delay("90m")
valley = op.Watercourse([station, bypass])


def case(start: datetime, hours: int) -> op.Case:
    end = cast(datetime, Clock(start).time(hours))
    prices = [30.0 + 40.0 * (h % 12 in (4, 5, 6, 7)) for h in range(hours)]
    return (
        valley.case(start, end, every="1h")
        .observe({lake.storage: 3e6})
        .expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.01})
    )


def lowered[T: op.Time](known: op.Case[T]) -> dict[str, Any]:
    return cast(dict[str, Any], json.loads(json.dumps(known._for_core()[0])))


class Rows[T]:
    """As a series of pandas: values with an index."""

    def __init__(self, values: Iterable[T], index: Iterable[object]) -> None:
        self.values, self.index = list(values), list(index)

    def __len__(self) -> int:
        return len(self.values)

    def __iter__(self) -> Iterator[T]:
        return iter(self.values)

    def __array__(self) -> object:
        raise NotImplementedError


def interval_means(trace: op.Series, windows: op.Series) -> list[float]:
    """The mean of a trace of values at moments, joined by straight lines, in each window."""
    points = list(zip(trace.times, trace, strict=True))
    means = []
    for a, b in zip(windows.times, windows.ends, strict=True):
        inside = [(t, v) for t, v in points if a <= t <= b]
        pieces = pairwise(inside)
        area = sum((t1 - t0).total_seconds() * (v0 + v1) / 2 for (t0, v0), (t1, v1) in pieces)
        means.append(area / (b - a).total_seconds())
    return means


class Course:
    """The past in JSON, with constant values."""

    def __init__(self, history: dict[str, list[float]]) -> None:
        self.windows = list(zip(pairwise(history["times"]), history["values"], strict=True))

    def total(self, a: float, b: float) -> float:
        overlap = (max(0.0, min(b, d) - max(a, c)) * v for (c, d), v in self.windows)
        return sum(overlap)
