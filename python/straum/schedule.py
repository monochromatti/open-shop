"""A solved or simulated schedule, read with the expressions that state limits."""

from __future__ import annotations

import bisect
import html
import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from datetime import datetime
from enum import StrEnum
from functools import cached_property
from itertools import pairwise
from typing import TypedDict, cast

from . import _native
from ._clock import Clock, Duration, Time, hours, seconds
from ._core_case import CoreCase
from ._errors import InputError, SearchEvent, choices
from ._json import Json
from ._limits import Limit
from ._past import History, Observed, Record
from .expected import PRICE, Expected
from .quantities import (
    Allocation,
    Always,
    At,
    AtMost,
    Between,
    Every,
    Observation,
    Part,
    Rolling,
    Subject,
)
from .tables import Cell, Series, Table

type Readable = Observation[Limit] | AtMost[Limit] | Allocation | Expected
type Windows = Sequence[tuple[float, float]]


class StopReason(StrEnum):
    """Why a search returned a verified schedule."""

    GAP_REACHED = "gap_reached"
    TIME_LIMIT = "time_limit"
    SEARCH_FINISHED = "search_finished"


@dataclass(frozen=True)
class Income:
    """What the objective consists of. Costs are positive numbers."""

    energy: float
    """Sale of generated power, less the cost of pumping."""
    reservoirs: float
    """Change in the value of stored water."""
    rivers: float
    """Change in the value of water on its way."""
    reserves: float
    reserve_shortfall: float
    starts: float
    stops: float
    gate_movements: float
    limits: float
    """Cost of what lies outside the priced limits."""
    remaining_water: float
    """Value of all water left at the end, and not its change. It is no part of `total`.
    `future_income` states it, and a `water_value` counts from an empty reservoir or river."""

    @property
    def total(self) -> float:
        """The objective, which counts changes in the value of water."""
        costs = (
            self.reserve_shortfall + self.starts + self.stops + self.gate_movements + self.limits
        )
        return self.energy + self.reservoirs + self.rivers + self.reserves - costs

    @property
    def to_go(self) -> float:
        """Income in the case plus the value of all water left at its end.

        Unlike `total`, it can be compared and averaged between different initial
        volumes and values of water, as `cuts_from_incomes` needs.
        """
        return self.total - self.reservoirs - self.rivers + self.remaining_water


@dataclass(frozen=True)
class Bound:
    """No schedule on the time steps of this bound earns more than `upper`."""

    upper: float
    gap: float | None
    """Distance to the bound, relative to the income on these time steps. None if the
    schedule breaks a limit on these time steps, so that the bound does not concern it."""
    absolute_gap: float | None
    """The same distance in the currency."""


@dataclass(frozen=True)
class Outcome[T: Time = datetime]:
    """What a limit observed and cost."""

    cost: float
    """Cost of what lies outside the limit."""
    values: Series[T]
    """The limited quantity in each window, in the unit of the bound."""
    deviations: Series[T]
    """How far each value lies outside the limit."""


@dataclass(frozen=True)
class Violation[T: Time = datetime]:
    """Something that lies outside its range or limit."""

    name: str
    """The name of the limit, or the quantity."""
    time: T
    since: T
    """When it is first broken. What breaks first can be the cause of the others."""
    amount: float
    """How far above, or below if negative."""
    unit: str
    """Of the amount. Empty for a state, a count or a share."""
    relative: float
    """The amount relative to the scale of the quantity. Infinite for a broken rule."""

    def __str__(self) -> str:
        if not math.isfinite(self.relative):
            return f"{self.name} is not kept at {self.time}"
        size = f"{abs(self.amount):,.6g} {self.unit}".strip()
        side = "above" if self.amount > 0 else "below"
        return f"{self.name} is {size} {side} its limit at {self.time}"


class _Outcome(TypedDict):
    name: str
    windows: list[tuple[float, float]]
    values: list[float]
    deviations: list[float]
    cost: float


class _Components(TypedDict):
    energy_revenue: float
    reservoir_value: float
    transit_value: float
    reserve_revenue: float
    reserve_shortfall_cost: float
    startup_cost: float
    shutdown_cost: float
    gate_adjustment_cost: float
    limit_cost: float
    remaining_water_value: float


class _Gap(TypedDict):
    relative: float
    absolute: float


class _Bound(TypedDict):
    upper_bound: float
    gap: _Gap | None


class _Reserve(TypedDict):
    """MW by unit and interval, and what is missing in each interval."""

    units: list[str]
    up: list[list[float]]
    down: list[list[float]]
    up_shortfall: list[float]
    down_shortfall: list[float]


class _Summary(TypedDict):
    """What the core reports beside trajectories."""

    grid: list[float]
    objective: float
    verified: bool
    income: _Components
    bound: _Bound | None
    limits: list[_Outcome]
    reserves: dict[str, _Reserve]


class _Outcomes[T: Time](dict[str, Outcome[T]]):
    """Outcomes by the name of the limit."""

    def __missing__(self, name: str) -> Outcome[T]:
        raise KeyError(f"no outcome is named {name}; {choices(name, self)}")


class Schedule[T: Time = datetime]:
    """The operation of some hours, and the simulation of what it does to the watercourse."""

    def __init__(
        self,
        solution: _native.Solution,
        case: CoreCase,
        *,
        stop_reason: StopReason | None = None,
    ) -> None:
        self._solution = solution
        self._case = case
        self._network = case.network
        self._expected = case.expected
        self._past = case.past
        self._limits = case.limits
        self._read: dict[tuple[object, str], tuple[Windows, Sequence[float]]] = {}
        self._stop_reason = stop_reason

    @property
    def stop_reason(self) -> StopReason | None:
        """Why the search stopped; None for simulations and unverified attempts."""
        return self._stop_reason

    @cached_property
    def _summary(self) -> _Summary:
        return cast(_Summary, json.loads(self._solution.summary()))

    @property
    def _clock(self) -> Clock:
        return self._expected.clock

    def _time(self, hour: float) -> T:
        return cast(T, self._clock.time(hour))

    @property
    def _grid(self) -> list[float]:
        return self._summary["grid"]

    @property
    def objective(self) -> float:
        """Income less costs, in the currency of the prices."""
        return self._summary["objective"]

    @property
    def verified(self) -> bool:
        """Whether an independent simulation on finer time steps keeps every limit."""
        return self._summary["verified"]

    @property
    def start(self) -> T:
        """When the first interval begins: a date, or hours if the case has no dates."""
        return self._time(self._grid[0])

    @property
    def end(self) -> T:
        """When the last interval ends."""
        return self._time(self._grid[-1])

    @property
    def income(self) -> Income:
        """What the objective consists of, currency."""
        parts = self._summary["income"]
        return Income(
            energy=parts["energy_revenue"],
            reservoirs=parts["reservoir_value"],
            rivers=parts["transit_value"],
            reserves=parts["reserve_revenue"],
            reserve_shortfall=parts["reserve_shortfall_cost"],
            starts=parts["startup_cost"],
            stops=parts["shutdown_cost"],
            gate_movements=parts["gate_adjustment_cost"],
            limits=parts["limit_cost"],
            remaining_water=parts["remaining_water_value"],
        )

    @property
    def bound(self) -> Bound | None:
        """What any schedule on the time steps of the case can earn at most.

        The solve found it, or None. If it has no `gap`, use `find_bound`.
        """
        bound = self._summary["bound"]
        if bound is None:
            return None
        gap = bound["gap"]
        relative, absolute = (gap["relative"], gap["absolute"]) if gap else (None, None)
        return Bound(bound["upper_bound"], relative, absolute)

    def find_bound(self, *, time_limit: Duration = "30s") -> Bound | None:
        """Calculate what any schedule on the time steps of this one can earn at most.

        These can be finer than the steps of the case. Schedules that need other steps can
        still earn more. There is still no `gap` if a limit is just missed when all parts
        of the watercourse get the same steps. None if no bound was found in time.

        Raises:
            InputError: The schedule breaks a limit, as a simulation can.
        """
        found = self._solution.find_bound(seconds(time_limit))
        return Bound(found[0], *(found[1] or (None, None))) if found else None

    @cached_property
    def violations(self) -> tuple[Violation[T], ...]:
        """What the schedule breaks, the worst first.

        Each has the name of a limit, or of a quantity such as `lake.storage` that leaves the
        range of its component, and appears once, where it is farthest outside. None does not
        mean `verified`: finer time steps can change the schedule by more than the accuracy.
        """
        if self.verified:
            return ()
        totals = {limit.name: limit.subject for limit in self._limits if limit.subject.amount}
        found: list[Violation[T]] = []
        for name, hour, since, amount, unit, relative in self._solution.violations():
            if name in totals and name in self.limits:
                windows = next(o["windows"] for o in self._summary["limits"] if o["name"] == name)
                length = next(end - start for start, end in windows if end == hour)
                amount *= _unit(totals[name], length)
                unit = "m³" if totals[name].kind == "flow" else "MWh"
            times = self._time(hour), self._time(since)
            found.append(Violation(name, *times, amount, unit, relative))
        return tuple(found)

    @cached_property
    def log(self) -> tuple[SearchEvent, ...]:
        """The steps of the search that found the schedule. A simulation has none."""
        return tuple(SearchEvent(*event) for event in self._solution.log())

    @cached_property
    def limits(self) -> Mapping[str, Outcome[T]]:
        """What each limit of the case observed and cost, by name.

        Limits at every moment, and those on heads, ranges, openings and states, have
        no values. A limit without any period in the schedule is left out.
        """
        reported = {outcome["name"]: outcome for outcome in self._summary["limits"]}
        found = _Outcomes[T]()
        for limit in self._limits:
            name = limit.name
            if limit.subject.kind == "reserve":
                found[name] = self._reserve_outcome(limit)
                continue
            if name not in reported:
                continue
            seen = reported[name]
            units = [_unit(limit.subject, b - a) for a, b in seen["windows"]]
            values = [u * v for u, v in zip(units, seen["values"], strict=True)]
            deviations = [u * v for u, v in zip(units, seen["deviations"], strict=True)]
            windows = seen["windows"]
            found[name] = Outcome(
                seen["cost"], self._series(windows, values), self._series(windows, deviations)
            )
        return found

    def _reserve_outcome(self, limit: Limit) -> Outcome[T]:
        part = limit.subject.parts[0]
        reserve = self._summary["reserves"][part.name]
        missing = reserve["up_shortfall" if part.direction == "up" else "down_shortfall"]
        windows = list(pairwise(self._grid))
        if limit.lower is None:
            missing = [0.0] * len(windows)
        price = limit.price if isinstance(limit.price, (int, float)) else 0.0
        cost = math.fsum(price * mw * (b - a) for mw, (a, b) in zip(missing, windows, strict=True))
        values = self._reserved(part)
        return Outcome(
            cost, self._series(windows, values), self._series(windows, [-mw for mw in missing])
        )

    # Reading quantities

    def __getitem__(self, quantity: Readable) -> Series[T]:
        """One value for each window of the expression, or each interval of the case.

        Flow, power, head and expected values are means over the interval, and storage and
        level the values at its beginning. The value at the end is
        `schedule[lake.level.at(schedule.end)]`. A change from before the start counts where
        the case knows it. Of a calendar period that is only partly in the schedule, that part
        counts, unless it has `partial="drop"`.
        """
        return self._series(*self._observe(quantity))

    def select(self, *quantities: Readable, **named: Readable) -> Table:
        """Several quantities side by side, with the time at which each row begins.

        The rows are those of the quantity with the most windows.
        """
        columns = {**{repr(q): q for q in quantities}, **named}
        read = {name: self._observe(q) for name, q in columns.items()}
        windows = max((w for w, _ in read.values()), key=len, default=[])
        table = Table({"time": tuple(self._clock.time(a) for a, _ in windows)})
        for name, (own, values) in read.items():
            found = dict(zip(own, values, strict=True))
            if not found.keys() <= set(windows):
                raise InputError(
                    f"{name} has other windows of time than the rest of the table: "
                    "read it by itself, schedule[...]"
                )
            cells: tuple[Cell, ...] = tuple(found.get(window) for window in windows)
            table[name] = cells
        return table

    def trace(self, quantity: Observation[Limit] | Expected) -> Series[T]:
        """The course within the intervals, on the time steps of the simulation.

        Flow and power are constant from each time to its end. Storage, level and head
        are given at moments, with straight lines in between. What the case expects has
        one value in each interval.
        """
        if isinstance(quantity, Expected):
            return self[quantity]
        seen = quantity._subject
        if not seen.itself:
            raise InputError("a trace shows a quantity itself, not a measure of it")
        return self._series(*self._reading(seen, "always"))

    def _series(self, windows: Windows, values: Sequence[float]) -> Series[T]:
        time = self._time
        return Series(
            tuple(time(a) for a, _ in windows), tuple(time(b) for _, b in windows), tuple(values)
        )

    def _reading(self, seen: Subject, window: Json) -> tuple[Windows, Sequence[float]]:
        """What the core reads of a quantity in a window."""
        key = (seen.key, json.dumps(window))
        if key not in self._read:
            reading = {
                "name": repr(seen),
                "quantity": self._case.quantity(seen),
                "measure": seen.measure,
                "window": window,
            }
            [read] = self._solution.observe(json.dumps([reading]))
            self._read[key] = read
        return self._read[key]

    def _reserved(self, part: Part) -> list[float]:
        reserve = self._summary["reserves"].get(part.name)
        if reserve is None or part.member not in (None, *reserve["units"]):
            raise InputError(f"the schedule has no such reserve: {part.name} {part.member or ''}")
        rows = reserve["up" if part.direction == "up" else "down"]
        chosen = [
            r for u, r in zip(reserve["units"], rows, strict=True) if part.member in (None, u)
        ]
        return [math.fsum(column) for column in zip(*chosen, strict=True)]

    def _observe(self, quantity: Readable) -> tuple[Windows, Sequence[float]]:
        if isinstance(quantity, Expected):
            known = self._expected[quantity]
            return self._hours(known), known
        if isinstance(quantity, AtMost):
            windows, values = self._observe(quantity._observation)
            return windows, [abs(v) for v in values]
        if not isinstance(quantity, (Observation, Allocation)):
            raise InputError(f"{quantity!r} is not a quantity, such as lake.level")
        seen = quantity._subject
        window = self._window(seen)
        if window is None:
            return (), ()
        if seen.kind == "reserve":
            windows, values = self._reserve(seen, window)
        else:
            windows, values = self._reading(seen, window)
        if seen.measure == "value":
            values = [_unit(seen, b - a) * v for (a, b), v in zip(windows, values, strict=True)]
        return windows, values

    def _reserve(self, seen: Subject, window: Json) -> tuple[Windows, Sequence[float]]:
        """Mean reserve capacity, MW, held in each interval."""
        if seen.measure != "value" or not isinstance(window, (str, dict)) or "rolling" in window:
            raise InputError(f"a reserve is read by its value in intervals or periods: {seen!r}")
        held = [math.fsum(c) for c in zip(*(self._reserved(p) for p in seen.parts), strict=True)]
        grid = self._grid
        windows: Windows = list(pairwise(grid))
        if isinstance(window, dict):
            periods = window.get("periods")
            edges = cast(list[float], periods if periods is not None else [window["at"]] * 2)
            windows = list(pairwise(edges))

        def mean(a: float, b: float) -> float:
            k = min(max(bisect.bisect_right(grid, a) - 1, 0), len(held) - 1)
            if a == b:
                return held[k]
            cells = zip(pairwise(grid), held, strict=True)
            return math.fsum(max(0.0, min(d, b) - max(c, a)) * v for (c, d), v in cells) / (b - a)

        return windows, [mean(a, b) for a, b in windows]

    def _hours(self, series: Series[Time]) -> Windows:
        """The windows of an expected series: the last ones of the grid."""
        return list(pairwise(self._grid))[len(self._grid) - 1 - len(series) :]

    def _window(self, seen: Subject) -> Json:
        """The window of the core, or None if no window lies in the schedule."""
        start, end = self._grid[0], self._grid[-1]
        match seen.window:
            case None:
                return "intervals"
            case Always():
                return "always"
            case Rolling(length):
                return {"rolling": hours(length)}
            case At(time):
                edges = [self._clock.hours(time)] * 2
            case Between(a, b):
                edges = [self._clock.hours(a), self._clock.hours(b)]
            case Every(length, partial):
                edges = self._clock.periods(length, start, end)
                if partial == "drop":
                    edges = [t for t in edges if start <= t <= end]
                    return {"periods": edges} if len(edges) > 1 else None
                return {"periods": [start, *edges[1:-1], end]}
        if edges[0] < start or edges[1] > end:
            raise InputError(f"{seen!r} lies outside the schedule")
        return {"at": edges[0]} if isinstance(seen.window, At) else {"periods": edges}

    # Continuing

    def _observed_at(self, time: Time) -> Observed:
        """What is known after carrying out the schedule until `time`.

        The core writes what its equations look back on. The past of storage, arrivals and
        tunnels, which only limits look back on, follows from the simulation.
        """
        clock, end = self._clock, self._clock.hours(time)
        case = json.loads(self._solution.restart_case(end))
        system = case["system"]
        values: dict[Observation[Limit], Record] = {}

        def note(quantity: Observation[Limit], history: dict[str, list[Json]] | None) -> None:
            if history is not None and history["times"]:
                times = tuple(t for t in history["times"] if isinstance(t, (int, float)))
                values[quantity] = Record(clock, History(times, tuple(history["values"])))

        def simulated(quantity: Observation[Limit]) -> History:
            windows, values = self._reading(quantity._subject, "always")
            pointwise = all(a == b for a, b in windows)
            times = [a for a, _ in windows] + ([] if pointwise else [windows[-1][1]])
            until = bisect.bisect_left(times, end - 1e-9)
            edges = (*times[:until], end)
            if pointwise:
                return History.lines(dict(zip(edges, values, strict=False)))
            return History(edges, tuple(values[:until])).merged()

        def goes_on(quantity: Observation[Limit], done: History) -> None:
            values[quantity] = Record(clock, self._past.get(quantity).followed_by(done))

        w = self._network
        for lake, row in zip(w.reservoirs, system["reservoirs"], strict=True):
            done = simulated(lake.storage)
            # The core keeps the storage at the start within its limits, whatever the rounding.
            ends = done.values[-1]
            assert isinstance(ends, list)
            last = [ends[0], row["initial_storage"]]
            goes_on(lake.storage, History(done.times, (*done.values[:-1], last)))
        for unit, row in zip(w.units, system["units"], strict=True):
            note(unit.running, row["history"].get("on"))
            note(unit.flow, row["history"].get("flow"))
            note(unit.power, row["history"].get("power"))
        for tunnel, row in zip(w.tunnels, system["tunnels"], strict=True):
            note(tunnel.opening, (row.get("gate") or {}).get("history"))
            goes_on(tunnel.flow, simulated(tunnel.flow))
        for river, row in zip(w.rivers, system["rivers"], strict=True):
            note(river.flow, row.get("history"))
            goes_on(river.arrival, simulated(river.arrival))
        return Observed(values, case["previous_interval_hours"])

    def __repr__(self) -> str:
        state = "verified" if self.verified else "not verified"
        if not self.verified and self.violations:
            state += f": {self.violations[0]}"
        return f"Schedule({self.start} to {self.end}, objective {self.objective:,.2f}, {state})"

    def _repr_html_(self) -> str:
        """In a notebook: what it earns, and the course of levels and power."""
        w = self._network
        shown: list[Readable] = [PRICE, *(plant.power for plant in w.plants)]
        table = self.select(*shown[:8], *(lake.level for lake in w.reservoirs[:8]))
        earned = {k: v for k, v in asdict(self.income).items() if abs(v) >= 0.005}
        income = "".join(f"<td>{k.replace('_', ' ')}: {v:,.2f}</td>" for k, v in earned.items())
        title = html.escape(repr(self))
        return f"<p>{title}</p><table><tr>{income}</tr></table>{table._repr_html_()}"


def _unit(subject: Subject, length: float) -> float:
    """What a value of the core amounts to in a window of some hours: m³ or MWh for a total."""
    if not subject.amount or subject.measure == "rate":
        return 1.0
    return length * (3600 if subject.kind == "flow" else 1)
