"""A solved or simulated schedule, read with the expressions that state limits."""

from __future__ import annotations

import bisect
import html
import json
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass
from functools import cached_property
from itertools import accumulate, pairwise
from typing import TypedDict, cast

from . import _native
from ._case import Network
from ._clock import Clock, Duration, Time, seconds
from ._errors import InputError, NoSolutionError, choices
from ._forecast import Forecast
from ._json import Json
from ._limits import Limit
from ._state import Record, State
from .components import OutsideLevel, Reservoir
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

type Readable = Observation[Limit] | AtMost[Limit] | Allocation | OutsideLevel | Expected
type Windows = Sequence[tuple[float, float]]


@dataclass(frozen=True)
class Course:
    """Values between edges in hours, or at them if there are as many."""

    edges: Sequence[float]
    values: Sequence[float]

    @property
    def pointwise(self) -> bool:
        return len(self.edges) == len(self.values)

    @cached_property
    def _integral(self) -> list[float]:
        cells = zip(pairwise(self.edges), self.values, strict=True)
        return [0.0, *accumulate((b - a) * v for (a, b), v in cells)]

    def at(self, time: float) -> float:
        k = min(max(bisect.bisect_right(self.edges, time) - 1, 0), len(self.edges) - 2)
        if not self.pointwise:
            return self.values[k]
        a, b = self.edges[k], self.edges[k + 1]
        share = (time - a) / (b - a)
        return (1 - share) * self.values[k] + share * self.values[k + 1]

    def mean(self, a: float, b: float) -> float:
        whole = Course(self.edges, self._integral)
        return (whole.at(b) - whole.at(a)) / (b - a)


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

    @property
    def total(self) -> float:
        costs = (
            self.reserve_shortfall + self.starts + self.stops + self.gate_movements + self.limits
        )
        return self.energy + self.reservoirs + self.rivers + self.reserves - costs


@dataclass(frozen=True)
class Bound:
    """No schedule on the same time steps earns more than `upper`."""

    upper: float
    gap: float
    """Distance from the schedule to the bound, relative to the objective."""


@dataclass(frozen=True)
class Outcome:
    """What a limit observed and cost."""

    cost: float
    """Cost of what lies outside the limit."""
    values: Series
    """The limited quantity in each window, in the unit of the bound."""
    deviations: Series
    """How far each value lies outside the limit."""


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


class _Bound(TypedDict):
    upper_bound: float
    relative_gap: float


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


class _Outcomes(dict[str, Outcome]):
    """Outcomes by the name of the limit."""

    def __missing__(self, name: str) -> Outcome:
        raise KeyError(f"no outcome is named {name}; {choices(name, self)}")


class Schedule:
    """The operation of some hours, and the simulation of what it does to the watercourse."""

    def __init__(
        self,
        solution: _native.Solution,
        network: Network,
        forecast: Forecast,
        limits: Mapping[Limit, str],
    ) -> None:
        self._solution = solution
        self._network = network
        self._forecast = forecast
        self._limits = dict(limits)
        self._summary = cast(_Summary, json.loads(solution.summary()))
        self._courses: dict[tuple[str, Part], Course] = {}
        self._inflow_values: tuple[dict[str, list[float]] | None, float] | None = None

    @property
    def _clock(self) -> Clock:
        return self._forecast._clock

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
    def start(self) -> Time:
        return self._clock.time(self._grid[0])

    @property
    def end(self) -> Time:
        return self._clock.time(self._grid[-1])

    @property
    def income(self) -> Income:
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
        )

    @property
    def bound(self) -> Bound | None:
        """A bound on what any schedule can earn, if the solve was given a gap."""
        bound = self._summary["bound"]
        return Bound(bound["upper_bound"], bound["relative_gap"]) if bound else None

    @cached_property
    def limits(self) -> Mapping[str, Outcome]:
        """What each limit of the case observed and cost, by name.

        Limits at every moment, and those on heads, ranges, openings and states, have
        no values. A limit without any period in the schedule is left out.
        """
        reported = {outcome["name"]: outcome for outcome in self._summary["limits"]}
        found = _Outcomes()
        for limit, name in self._limits.items():
            if limit.subject.kind == "reserve":
                found[name] = self._reserve_outcome(limit)
                continue
            if name not in reported:
                continue
            seen = reported[name]
            units = [amount_of(limit.subject, b - a) for a, b in seen["windows"]]
            values = [u * v for u, v in zip(units, seen["values"], strict=True)]
            deviations = [u * v for u, v in zip(units, seen["deviations"], strict=True)]
            windows = seen["windows"]
            found[name] = Outcome(
                seen["cost"], self._series(windows, values), self._series(windows, deviations)
            )
        return found

    def _reserve_outcome(self, limit: Limit) -> Outcome:
        part = limit.subject.parts[0]
        reserve = self._summary["reserves"][part.name]
        missing = reserve["up_shortfall" if part.direction == "up" else "down_shortfall"]
        windows = list(pairwise(self._grid))
        if limit.lower is None:
            missing = [0.0] * len(windows)
        price = limit.price if isinstance(limit.price, (int, float)) else 0.0
        cost = math.fsum(price * mw * (b - a) for mw, (a, b) in zip(missing, windows, strict=True))
        values = self._course("reserve", part).values
        return Outcome(
            cost, self._series(windows, values), self._series(windows, [-mw for mw in missing])
        )

    # Reading quantities

    def __getitem__(self, quantity: Readable) -> Series:
        """One value for each window of the expression, or each interval of the case.

        Flow, power and expected values are means over the interval, and storage, level and head
        the values at its beginning. A change from before the start is left out.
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
                raise InputError("quantities in one table need the same windows of time")
            cells: tuple[Cell, ...] = tuple(found.get(window) for window in windows)
            table[name] = cells
        return table

    def trace(self, quantity: Observation[Limit]) -> Series:
        """The course within the intervals, on the time steps of the simulation.

        Flow and power are constant from each time to its end. Storage, level and head
        are given at moments, with straight lines in between.
        """
        seen = quantity._subject
        if seen.measure != "value" or not isinstance(seen.window, (Always, type(None))):
            raise InputError("a trace shows a quantity itself, not a measure of it")
        course = self._sum(seen)
        edges = course.edges
        windows = [(t, t) for t in edges] if course.pointwise else list(pairwise(edges))
        return self._series(windows, course.values)

    def _series(self, windows: Windows, values: Sequence[float]) -> Series:
        time = self._clock.time
        return Series(
            tuple(time(a) for a, _ in windows), tuple(time(b) for _, b in windows), tuple(values)
        )

    def _course(self, kind: str, part: Part) -> Course:
        key = (kind, part)
        if key not in self._courses:
            if part.group == "reserve":
                self._courses[key] = Course(self._grid, self._reserved(part))
            elif part.group == "river" and kind == "running":
                flow = self._course("flow", part)
                self._courses[key] = Course(flow.edges, [float(q > 0) for q in flow.values])
            else:
                read = "arrival" if part.arriving else "opening" if kind == "open_gates" else kind
                edges, values = self._solution.trajectory(f"{part.group}.{read}", part.name)
                if kind == "open_gates":
                    values = [float(b > 0) for b in values]
                self._courses[key] = Course(edges, values)
        return self._courses[key]

    def _reserved(self, part: Part) -> list[float]:
        reserve = self._summary["reserves"].get(part.name)
        if reserve is None or part.member not in (None, *reserve["units"]):
            raise InputError(f"the schedule has no such reserve: {part.name} {part.member or ''}")
        rows = reserve["up" if part.direction == "up" else "down"]
        chosen = [
            r for u, r in zip(reserve["units"], rows, strict=True) if part.member in (None, u)
        ]
        return [math.fsum(column) for column in zip(*chosen, strict=True)]

    def _sum(self, seen: Subject) -> Course:
        kind = "level" if seen.kind == "head" else seen.kind
        terms = [(1.0, self._course(kind, part)) for part in seen.parts]
        if seen.kind == "head":
            terms[1] = (-1.0, terms[1][1])
        for data in seen.added:
            known = self._forecast._held(data)
            values = [known.mean(a, b) or 0.0 for a, b in pairwise(self._grid)]
            terms.append((1.0, Course(self._grid, values)))
        if len(terms) == 1:
            return terms[0][1]
        edges = sorted({t for _, course in terms for t in course.edges})
        pointwise = any(course.pointwise for _, course in terms)
        at = edges if pointwise else edges[:-1]
        return Course(edges, [math.fsum(s * c.at(t) for s, c in terms) for t in at])

    def _observe(self, quantity: Readable) -> tuple[Windows, Sequence[float]]:
        if isinstance(quantity, OutsideLevel):
            return self._observe(quantity._expected)
        if isinstance(quantity, Expected):
            known = self._forecast[quantity]
            return self._hours(known), known
        if isinstance(quantity, AtMost):
            windows, values = self._observe(quantity._observation)
            return windows, [abs(v) for v in values]
        seen = quantity._subject
        windows = self._windows(seen)
        course = self._sum(seen)
        value: Callable[[float, float], float] = (
            course.mean if seen.kind in ("flow", "power", "reserve") else lambda a, _: course.at(a)
        )
        if seen.measure == "range":
            return windows, [_range(course, a, b) for a, b in windows]
        if seen.measure == "value":
            return windows, [amount_of(seen, b - a) * value(a, b) for a, b in windows]
        if seen.kind in ("storage", "level"):
            changes = [course.at(b) - course.at(a) for a, b in windows]
            if seen.measure == "rate":
                changes = [c / (b - a) for c, (a, b) in zip(changes, windows, strict=True)]
            return windows, changes
        # A change from the time before the start is not part of the schedule.
        changes = []
        for before, now in pairwise(windows):
            change = value(*now) - value(*before)
            middles = (now[0] + now[1] - before[0] - before[1]) / 2
            changes.append(change / middles if seen.measure == "rate" else change)
        return windows[1:], changes

    def _hours(self, series: Series) -> Windows:
        """The windows of an expected series: the last ones of the grid."""
        return list(pairwise(self._grid))[len(self._grid) - 1 - len(series) :]

    def _windows(self, seen: Subject) -> list[tuple[float, float]]:
        start, end = self._grid[0], self._grid[-1]
        match seen.window:
            case None:
                return list(pairwise(self._grid))
            case At(time):
                at = self._clock.hours(time)
                windows = [(at, at)]
            case Between(a, b):
                windows = [(self._clock.hours(a), self._clock.hours(b))]
            case Every(length, _):
                edges = self._clock.periods(length, start, end)
                return list(pairwise([start, *edges[1:-1], end]))
            case Always() | Rolling():
                raise InputError(f"read the quantity itself, or its trace, instead of {seen!r}")
        if windows[0][0] < start or windows[0][1] > end:
            raise InputError(f"{seen!r} lies outside the schedule")
        return windows

    # Continuing

    def _state_at(self, time: Time) -> State:
        """The state after carrying out the schedule until `time`, where another case can start."""
        case = json.loads(self._solution.remaining_case(self._clock.hours(time)))
        clock, system = self._clock, case["system"]
        values: dict[tuple[str, Part], float | Record] = {}

        def note(kind: str, part: Part, history: dict[str, list[Json]] | None) -> None:
            if history is not None and history["times"]:
                values[kind, part] = _record(clock, history)

        for r in system["reservoirs"]:
            part = Part("reservoir", r["name"])
            values["storage", part] = r["initial_storage"]
            note("storage", part, r.get("history"))
        for unit in system["units"]:
            for kind, name in (("running", "on"), ("flow", "flow"), ("power", "power")):
                note(kind, Part("unit", unit["name"]), unit["history"].get(name))
        for tunnel in system["tunnels"]:
            gate = tunnel.get("gate") or {}
            note("opening", Part("tunnel", tunnel["name"]), gate.get("history"))
        for river in system["rivers"]:
            note("flow", Part("river", river["name"]), river.get("history"))
        limits = {
            limit["name"]: _record(clock, limit["history"])
            for limit in case["limits"]
            if limit.get("history", {}).get("times")
        }
        return State.recorded(values, limits, case["previous_interval_hours"])

    def inflow_value(self, reservoir: Reservoir, *, time_limit: Duration = "60s") -> Series:
        """What one more m³ of inflow in each interval would earn.

        Raises:
            NoSolutionError: The schedule can still be improved, so it has no such price.
        """
        if self._inflow_values is None:
            self._inflow_values = self._solution.inflow_values(seconds(time_limit))
        prices, residual = self._inflow_values
        if prices is None:
            raise NoSolutionError(f"the schedule is not stationary (residual {residual:.2g})")
        return self._series(list(pairwise(self._grid)), prices[reservoir.name])

    def __repr__(self) -> str:
        state = "verified" if self.verified else "not verified"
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


def amount_of(subject: Subject, length: float) -> float:
    """What a mean amounts to in a window of some hours: m³ or MWh for a total."""
    if not subject.amount:
        return 1.0
    return length * (3600 if subject.kind == "flow" else 1)


def _record(clock: Clock, history: dict[str, list[Json]]) -> Record:
    times = tuple(t for t in history["times"] if isinstance(t, (int, float)))
    return Record(clock, times, tuple(history["values"]))


def _range(course: Course, a: float, b: float) -> float:
    inside = [v for t, v in zip(course.edges, course.values, strict=True) if a < t < b]
    values = [course.at(a), *inside, course.at(b)]
    return max(values) - min(values)
