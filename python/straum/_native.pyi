"""Native kernel. Cases, controls and accuracies are JSON; times are hours."""

from collections.abc import Callable
from typing import final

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
def check(case: str) -> None: ...

type Cuts = tuple[list[tuple[float, list[tuple[float, float]]]], list[float]]
"""Income, with the volume and the value of a m³ of each reservoir; excess of each sample."""

type Matrices = list[list[list[float]]]

def cuts_from_incomes(
    reservoirs: list[str], volumes: list[list[float]], incomes: list[float]
) -> Cuts: ...
def score(forecast: str, outcome: list[float]) -> tuple[float, float]: ...
def persistence(scores: Matrices) -> tuple[Matrices, Matrices]: ...

@final
class Outlook:
    def __new__(
        cls, forecasts: str, bands: list[list[float]], same_day: Matrices, next_day: Matrices
    ) -> Outlook: ...
    def states(self) -> int: ...
    def initial(self) -> list[float]: ...
    def transitions(self) -> Matrices: ...
    def courses(self, day: int, state: int) -> list[list[float]]: ...

def value_future(
    cases: list[list[str]],
    outlook: Outlook,
    reservoirs: list[str],
    volumes: list[list[float]],
    transit_to: dict[str, str],
    *,
    seconds: float,
    gap: float | None = None,
    absolute_gap: float | None = None,
    accuracy: str | None = None,
    progress: Callable[[int, int], object] | None = None,
) -> tuple[Cuts, list[list[Cuts]], Matrices, float, int]: ...
def simulate(case: str, controls: str) -> Solution: ...
def circle(diameter: float) -> str: ...
