"""Native kernel. Cases, controls and accuracies are JSON; times are hours."""

from collections.abc import Callable
from typing import Literal, final

type Event = tuple[float, str, float | None, bool, str]
"""Seconds, step, objective, whether verified, and all of it as one line."""

@final
class Solution:
    def observe(self, readings: str) -> list[tuple[list[tuple[float, float]], list[float]]]: ...
    def violations(self) -> list[tuple[str, float, float, float, str, float]]: ...
    def log(self) -> list[Event]: ...
    def summary(self) -> str: ...
    def find_bound(self, seconds: float) -> tuple[float, tuple[float, float] | None] | None: ...
    def restart_case(self, time: float) -> str: ...

def solve(
    case: str,
    *,
    seconds: float,
    gap: float | None = None,
    absolute_gap: float | None = None,
    accuracy: str | None = None,
    start: Solution | None = None,
    shift: float = 0.0,
    progress: Callable[[Event], object] | None = None,
) -> Solution: ...
def solve_until(
    case: str,
    *,
    seconds: float,
    gap: float | None,
    absolute_gap: float | None,
    accuracy: str | None,
    start: Solution | None,
    shift: float,
) -> tuple[Solution | None, Literal["gap_reached", "time_limit", "search_finished"]]: ...
def check(case: str) -> None: ...

type Cuts = tuple[list[tuple[float, list[tuple[float, float]]]], list[float]]
"""Income, with the volume and the value of a m³ of each reservoir; excess of each sample."""

type Matrix = list[list[float]]

@final
class StorageSamples:
    def __new__(
        cls, reservoirs: list[str], volumes: list[list[float]], transit_to: dict[str, str]
    ) -> StorageSamples: ...
    def value(self, incomes: list[float]) -> Cuts: ...

@final
class Forecast:
    @staticmethod
    def percentiles(levels: list[float], courses: list[list[float]]) -> Forecast: ...
    @staticmethod
    def ensemble(members: list[list[float]]) -> Forecast: ...
    def intervals(self) -> int: ...

@final
class Persistence:
    @staticmethod
    def constant(next_day: list[float], same_day: Matrix) -> Persistence: ...
    @staticmethod
    def from_archive(
        archive: list[list[list[tuple[Forecast, list[float]]]]],
    ) -> tuple[Persistence, list[list[tuple[float, float, float]]]]: ...

@final
class Outlook:
    def __new__(
        cls, forecasts: list[list[Forecast]], bands: list[list[float]], persistence: Persistence
    ) -> Outlook: ...
    def states(self) -> int: ...
    def probabilities(self, day: int) -> list[float]: ...
    def transitions(self) -> list[Matrix]: ...
    def courses(self, day: int, state: int) -> list[list[float]]: ...

def value_future(
    cases: list[list[str]],
    outlook: Outlook,
    samples: StorageSamples,
    *,
    seconds: float,
    absolute_gap: float | None = None,
    accuracy: str | None = None,
    progress: Callable[[int, int], object] | None = None,
) -> tuple[Cuts, list[list[Cuts]], list[Matrix], float, int]: ...
def simulate(case: str, controls: str) -> Solution: ...
def circle(diameter: float) -> str: ...
