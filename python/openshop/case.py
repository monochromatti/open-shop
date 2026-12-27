"""A case: some hours of a watercourse, with what is observed, expected and limited."""

from __future__ import annotations

import html
import json
import math
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from itertools import pairwise
from numbers import Real
from typing import Self, cast

from . import _native
from ._case import Lowering, Network, explain, levels
from ._clock import Clock, Duration, Time, moment, seconds, times
from ._errors import InputError, choices
from ._forecast import Forecast
from ._json import Json
from ._limits import AtMostOne, Limit, Rule, WaitAfterClosing
from ._state import Histories, Past, State, observed
from .components import OutsideLevel, Reservoir
from .expected import (
    PRICE,
    Data,
    Dated,
    Expected,
    FutureIncome,
    Values,
    Worth,
    anchored,
    brief,
    dated,
)
from .quantities import (
    Allocation,
    Flow,
    LeastValue,
    Level,
    Opening,
    Part,
    PricedValue,
    Quantity,
    Running,
    TerminalSum,
    TerminalValue,
    WaterValue,
)
from .schedule import Schedule
from .tables import Series

type Expectable = Expected | OutsideLevel | Worth | FutureIncome
"""What a case can expect."""

type Decision = Flow | Running | Opening | Allocation
"""What a simulation can be told."""


@dataclass(frozen=True)
class Accuracy:
    """Differences that finer time steps may still make to a verified schedule."""

    absolute_storage: float = 2000.0
    """m³."""
    relative_storage: float = 1e-3
    """Share of the usable storage. The smaller of the two applies."""
    level: float = 1e-2
    """m."""
    relative_objective: float = 1e-3


@dataclass(frozen=True, eq=False, repr=False)
class Case:
    """Some hours of a watercourse. Say what is known step by step, and solve.

    ```python
    base = (
        valley.case(start, end, every="1h")
        .observe({lake.level: 101.3})
        .expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.009})
        .limit(ramp=station.power.rate().abs() <= 12)
    )
    schedule = base.solve()
    ```

    Every step returns another case, so studies can branch off. What is said later
    about the same thing replaces what was said before, and all else stays.
    """

    _network: Network
    times: tuple[Time, ...]
    """When each interval begins, and decisions can change."""
    end: Time
    _state: State = field(default_factory=State)
    _expected: Mapping[Expected, Dated] = field(default_factory=dict)
    _worth: Mapping[Worth, float] = field(default_factory=dict)
    _future: TerminalValue | None = None
    _limits: Mapping[str, tuple[Rule, ...]] = field(default_factory=dict)
    _earlier: Schedule | None = None

    @classmethod
    def _of(
        cls, network: Network, start: Time, end: Time, every: Duration | Mapping[Time, Duration]
    ) -> Case:
        start, end = moment(start), moment(end)
        clock = Clock(start if isinstance(start, datetime) else None)
        steps = every if isinstance(every, Mapping) else {start: every}
        lengths = {clock.hours(t): (moment(t), step) for t, step in steps.items()}
        begins = sorted(lengths)
        if not clock.hours(start) < clock.hours(end):
            raise InputError("a case must end after its start")
        if not begins or begins[0] != clock.hours(start) or begins[-1] >= clock.hours(end):
            raise InputError("every: the first step begins at the start, and all before the end")
        edges = [*(lengths[hour][0] for hour in begins), end]
        found = [
            time
            for (a, b), hour in zip(pairwise(edges), begins, strict=True)
            for time in times(cast(datetime, a), cast(datetime, b), every=lengths[hour][1])
        ]
        return cls(network, tuple(found), end)

    @property
    def start(self) -> Time:
        return self.times[0]

    # What is known

    def observe[Q: Quantity | Level](self, values: Mapping[Q, Past]) -> Self:
        """State the watercourse at the start, and its past.

        ```python
        case.observe({lake.level: 101.3, g1.running: 1, river.flow: {ten: 4.0, eleven: 5.0}})
        ```

        Every reservoir needs a level or a storage. A unit without any past has just
        been stopped, a river without one was dry, and a gate without one may move
        freely at first. A limit that looks back on arrivals needs those before the
        start as `arrival`.

        After `continue_from`, values with times change what the schedule did from the
        first of these times on. A unit that has tripped stops both its flow and power:

        ```python
        case.continue_from(morning, at=noon).observe({g1.running: {ten_past_eleven: 0}})
        ```

        There, `running` or `opening` as a number says how it is just now.
        """
        lakes = {lake.name: lake for lake in self._network.reservoirs}
        known = _observable(self._network)
        found: dict[tuple[str, Part], Past] = {}
        for quantity, past in values.items():
            kind, part = observed(quantity)
            if part not in known:
                raise InputError(
                    f"cannot observe {quantity!r}; {choices(part.name, (p.name for p in known))}"
                )
            course = _past(quantity, past)
            if kind == "level":
                kind, course = "storage", _storage(lakes[part.name], course)
            if (kind, part) in found:
                raise InputError(f"{part.name}: give either its level or its storage")
            found[kind, part] = course
        return replace(self, _state=self._state.corrected(found))

    def expect[K: Expectable](self, values: Mapping[K, Values | TerminalValue]) -> Self:
        """State what comes from outside: prices, inflows, and what water will be worth.

        ```python
        case.expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.009})
        ```

        Every case expects a price, and for each reservoir an inflow and a water value.
        Where the value of water depends on how full several reservoirs are, expect a
        `future_income` in place of their water values:

        ```python
        case.expect({valley.future_income: op.minimum(cut_1, cut_2)})
        ```
        """
        possible = {repr(key): key for key in _expectable(self._network)}
        expected, worth, future = dict(self._expected), dict(self._worth), self._future
        for key, value in values.items():
            name = repr(key)
            if possible.get(name) != key:
                raise InputError(f"cannot expect {name}; {choices(name, possible)}")
            if isinstance(key, FutureIncome):
                future = _income(value)
            elif isinstance(value, (WaterValue, LeastValue, PricedValue, TerminalSum)):
                raise InputError(f"{name}: only future_income can depend on storage")
            elif isinstance(key, Worth):
                if not isinstance(value, Real) or not math.isfinite(value):
                    raise InputError(f"{name} is one number, for a m³ at the end of the case")
                worth[key] = float(value)
            else:
                source = key._expected if isinstance(key, OutsideLevel) else key
                expected[source] = _dated(name, value, self.times, self.end)
        return replace(self, _expected=expected, _worth=worth, _future=future)

    def limit(self, **limits: Rule | Iterable[Rule]) -> Self:
        """Restrict operation. A name stands for one limit, or for several of a kind.

        ```python
        case.limit(
            ramp=station.power.rate().abs() <= 12,
            firm=(station.power.mean(every="12h") >= 6).or_pay(80),
            available=[unit.running <= table[unit.name] for unit in valley.parts(op.Turbine)],
        )
        ```

        `Schedule.limits` has the outcomes by name, and several of a kind as
        `available[g1]`.
        """
        stated = {name: _rules(name, given, self.times, self.end) for name, given in limits.items()}
        return replace(self, _limits={**self._limits, **stated})

    def drop(self, *names: str) -> Self:
        """The case without the limits of these names."""
        for name in names:
            if name not in self._limits:
                raise InputError(f"no limit is named {name}; {choices(name, self._limits)}")
        return replace(self, _limits={n: r for n, r in self._limits.items() if n not in names})

    def continue_from(self, schedule: Schedule, *, at: Time | None = None) -> Self:
        """Start where an earlier schedule has been carried out until `at`.

        The start of the case moves to `at`, which by default is where it is. All that
        was observed before gives way to what the schedule has done. The solver first
        tries to improve on the rest of the schedule. Where the schedule itself starts,
        nothing has been done, and that is all that it is used for.

        ```python
        base.continue_from(morning, at=noon).observe({lake.level: 97.5}).solve()
        ```
        """
        now = moment(at) if at is not None else self.start
        clock = Clock(self.start if isinstance(self.start, datetime) else None)
        hour = clock.hours(now)
        if not clock.hours(self.start) - 1e-9 <= hour < clock.hours(self.end):
            raise InputError(f"{now} lies outside the case, {self.start} to {self.end}")
        if abs(hour - clock.hours(schedule.start)) < 1e-9 and now == self.start:
            return replace(self, _earlier=schedule)
        steps = schedule._forecast[PRICE].times
        if not any(abs(hour - clock.hours(t)) < 1e-9 for t in steps[1:]):
            raise InputError(
                f"{now} is not between two intervals of the schedule, "
                f"which goes from {schedule.start} to {schedule.end}"
            )
        later = (t for t in self.times if clock.hours(t) > hour + 1e-9)
        return replace(self, times=(now, *later), _state=schedule._state_at(now), _earlier=schedule)

    # What to do with it

    def validate(self) -> Self:
        """Check everything that `solve` would refuse, without solving.

        Raises:
            InputError: Something is missing, malformed or inconsistent.
        """
        case, _ = self._lowered()
        _native.check(json.dumps(case))
        return self

    def solve(
        self,
        *,
        time_limit: Duration = "60s",
        gap: float | None = None,
        accuracy: Accuracy | None = None,
    ) -> Schedule:
        """Find a schedule that earns as much as possible.

        The result is verified: an independent simulation on finer time steps
        keeps every limit.

        Args:
            time_limit: Time for the search. The solver can overrun it a little.
            gap: Require a bound within this share of the objective, such as 0.02.
            accuracy: Accuracy of the simulation in time.

        Raises:
            InfeasibleError: No schedule can keep every limit.
            NoSolutionError: No verified schedule was found, or none within the gap.
        """
        case, lowering = self._lowered()
        earlier, shift = self._earlier, 0.0
        if earlier is not None and earlier._clock.origin is not None:
            shift = lowering.forecast._clock.hours(earlier._clock.origin)
        solution = _native.solve(
            json.dumps(case),
            seconds=seconds(time_limit),
            gap=gap,
            accuracy=json.dumps(asdict(accuracy)) if accuracy is not None else None,
            start=earlier._solution if earlier is not None else None,
            shift=shift,
        )
        return Schedule(solution, self._network, lowering.forecast, lowering.names)

    def simulate[D: Decision](self, decisions: Mapping[D, Values]) -> Schedule:
        """Simulate given decisions without optimizing them.

        They state the flow of every unit and of every river that starts at a
        reservoir, and the opening of every gate. A reserve that is left out is 0.
        A unit runs while its flow is positive, unless `running` is stated.
        The result need not keep the limits; see `Schedule.verified`.
        """
        case, lowering = self._lowered()
        starts = lowering.forecast._starts
        stated: dict[tuple[str, Part], list[float]] = {}
        for quantity, data in decisions.items():
            values = lowering.forecast._held(_dated(repr(quantity), data, self.times, self.end))
            row = [values.at(t) for t in starts]
            seen = quantity._subject
            if len(seen.parts) != 1 or any(v is None for v in row):
                raise InputError(f"a simulation needs {quantity!r} from the start")
            stated[seen.kind, seen.parts[0]] = [v for v in row if v is not None]

        def take(kind: str, part: Part) -> list[float]:
            if (kind, part) not in stated:
                raise InputError(f"a simulation needs {part.name}.{kind}")
            return stated.pop((kind, part))

        w, idle = self._network, [0.0] * len(starts)
        units = [Part("unit", unit.name) for plant in w.plants for unit in plant.units]
        flows = [take("flow", unit) for unit in units]
        running = [
            take("running", unit) if ("running", unit) in stated else flow
            for unit, flow in zip(units, flows, strict=True)
        ]
        controls: dict[str, Json] = {
            "unit_flow": flows,
            "commitment": [[v > 0 for v in row] for row in running],
            "river_withdrawal": [
                take("flow", Part("river", r.name)) if isinstance(r.source, Reservoir) else idle
                for r in w.rivers
            ],
            "tunnel_opening": [
                take("opening", Part("tunnel", t.name)) if t._gate else [1.0] * len(starts)
                for t in w.tunnels
            ],
        }
        reserves: dict[str, list[Json]] = {
            direction: [
                [
                    stated.pop(("reserve", Part("reserve", r.name, False, direction, u.name)), idle)
                    for u in r.units
                ]
                for r in w.reserves
            ]
            for direction in ("up", "down")
        }
        if w.reserves:
            controls["reserve_capacity"] = reserves
        if stated:
            names = ", ".join(f"{part.name}.{kind}" for kind, part in stated)
            raise InputError(f"{names} cannot be prescribed: it follows from the other decisions")
        solution = _native.simulate(json.dumps(case), json.dumps(controls))
        return Schedule(solution, w, lowering.forecast, lowering.names)

    def _lowered(self) -> tuple[dict[str, Json], Lowering]:
        self._complete()
        forecast = Forecast(self.times, self.end, self._expected)
        past = Histories(self._state, forecast._clock, forecast._starts[0])
        lowering = Lowering(self._network, forecast, past)
        rules = [rule for group in self._limits.values() for rule in group]
        return lowering.json(PRICE, rules, self._terminal()), lowering

    def _terminal(self) -> TerminalSum:
        """Water values and future income together."""
        single = tuple(
            WaterValue(((Part(key.group, key.name), value),)) for key, value in self._worth.items()
        )
        future = self._future
        shared = future.terms if isinstance(future, TerminalSum) else (future,) if future else ()
        return TerminalSum((*single, *shared))

    def _complete(self) -> None:
        """Name everything that is missing at once."""
        lakes = self._network.reservoirs
        unseen = [f"{lake.name}.level" for lake in lakes if not self._state.gives(lake.storage)]
        valued = {
            part
            for term in self._terminal().terms
            for _, cuts in levels(term)
            for cut in cuts
            for part, _ in cut.slopes
        }
        needed = [PRICE, *(lake.inflow for lake in lakes)]
        unknown = [repr(key) for key in needed if key not in self._expected]
        unknown += [repr(r.water_value) for r in lakes if Part("reservoir", r.name) not in valued]
        steps = [
            f"{step}({{{', '.join(f'{name}: ...' for name in names)}}})"
            for step, names in (("observe", unseen), ("expect", unknown))
            if names
        ]
        if steps:
            raise InputError(f"the case still needs {' and '.join(steps)}")
        self._in_time()

    def _in_time(self) -> None:
        """Refuse series of other days, which would otherwise be held or do nothing."""
        clock = Clock(self.start if isinstance(self.start, datetime) else None)
        start, end = clock.hours(self.start), clock.hours(self.end)
        for key, values in self._expected.items():
            first = explain(repr(key), lambda v=values: _first(v, clock))
            if first > start + 1e-9:
                raise InputError(
                    f"{key!r}: the first value is from {clock.time(first)}, "
                    f"but the case starts {self.start}"
                )
        for rules in self._limits.values():
            for rule in rules:
                sides = (rule.lower, rule.upper) if isinstance(rule, Limit) else ()
                for side in sides:
                    if side is None or isinstance(side, Expected):
                        continue
                    name = rule.label or ""
                    if explain(name, lambda s=side: _first(s, clock)) >= end:
                        raise InputError(f"{rule.label}: its values begin after the case")
        # The last value would hold for ever, so a series that is too short is not noticed.
        for key, values in self._expected.items():
            if isinstance(values, Series):
                until = clock.hours(values.ends[-1])
            else:
                # Steps hold their last value, but a mapping of prices has one for each time.
                hours = sorted(map(clock.hours, dated(values) or {})) if key == PRICE else []
                if len(hours) < 2:
                    continue
                until = 2 * hours[-1] - hours[-2]
            if until < end - 1e-9:
                raise InputError(
                    f"{key!r}: known until {clock.time(until)}, but the case ends {self.end}"
                )

    # Showing it

    def _said(self) -> dict[str, list[tuple[str, str]]]:
        future = [("future_income", "from the water that is left")] if self._future else []
        return {
            "observe": self._state.described(),
            "expect": [
                *((repr(key), brief(value)) for key, value in self._expected.items()),
                *((repr(key), f"{value:g}") for key, value in self._worth.items()),
                *future,
            ],
            "limit": [
                (rule.label or name, repr(rule.named("")))
                for name, rules in self._limits.items()
                for rule in rules
            ],
        }

    def _title(self) -> str:
        return f"Case from {self.start} to {self.end}, {len(self.times)} intervals"

    def __repr__(self) -> str:
        lines = [self._title()]
        for step, rows in self._said().items():
            lines += [f"  {step:8}{name}: {text}" for name, text in rows]
        return "\n".join(lines)

    def _repr_html_(self) -> str:
        rows = "".join(
            f"<tr><th>{step if i == 0 else ''}</th>"
            f"<td>{html.escape(name)}</td><td>{html.escape(text)}</td></tr>"
            for step, said in self._said().items()
            for i, (name, text) in enumerate(said)
        )
        return f"<p>{html.escape(self._title())}</p><table>{rows}</table>"


def _first(values: Values, clock: Clock) -> float:
    """Hour from which values are known."""
    return min(map(clock.hours, dated(values) or {}), default=-math.inf)


def _observable(network: Network) -> list[Part]:
    w = network
    return [
        *(Part("reservoir", r.name) for r in w.reservoirs),
        *(Part("unit", unit.name) for plant in w.plants for unit in plant.units),
        *(Part("tunnel", t.name) for t in w.tunnels),
        *(Part("river", r.name, arriving) for r in w.rivers for arriving in (False, True)),
    ]


def _expectable(network: Network) -> list[Expectable]:
    w = network
    return [
        PRICE,
        *(r.inflow for r in w.reservoirs),
        *(r.water_value for r in w.reservoirs),
        FutureIncome(),
        *(r.inflow for r in w.rivers),
        *(r.water_value for r in w.rivers),
        *(b.level for b in w.boundaries),
        *(price for r in w.reserves for price in (r.up.price, r.down.price)),
        *(unit.reserve_available for r in w.reserves for unit in r.units),
    ]


def _past(quantity: Quantity | Level, past: Past) -> Past:
    try:
        course = anchored(past, (), 0.0)
    except InputError:
        raise InputError(
            f"{quantity!r}: observe one number, or a past with times, {{time: value}}"
        ) from None
    if isinstance(course, Expected):
        raise InputError(f"{quantity!r}: give numbers, not {course!r}")
    numbers = dated(course) if not isinstance(course, float) else {0.0: course}
    if numbers is None or not numbers or not all(map(math.isfinite, numbers.values())):
        raise InputError(f"{quantity!r}: a value is missing or not finite")
    return course if isinstance(course, float) else cast(Past, numbers)


def _storage(lake: Reservoir, level: Past) -> Past:
    if isinstance(level, float):
        return lake._storage_at(level)
    return {t: lake._storage_at(v) for t, v in (dated(level) or {}).items()}


def _dated(name: str, value: Data, times: tuple[Time, ...], end: Time) -> Dated:
    if isinstance(value, Expected):
        raise InputError(f"{name}: give numbers, not {value!r}")
    try:
        return cast(Dated, anchored(value, times, end))
    except InputError as error:
        raise InputError(f"{name}: {error}") from None


def _income(value: Values | TerminalValue) -> TerminalValue:
    if isinstance(value, (WaterValue, LeastValue, PricedValue, TerminalSum)):
        return value
    raise InputError("future_income depends on storage, as in 0.009 * lake.storage")


def _rules(
    name: str, given: Rule | Iterable[Rule], times: tuple[Time, ...], end: Time
) -> tuple[Rule, ...]:
    kinds = (Limit, AtMostOne, WaitAfterClosing)
    several = not isinstance(given, kinds) and isinstance(given, Iterable)
    rules: list[object] = [*cast(Iterable[Rule], given)] if several else [given]
    found: list[Rule] = []
    for rule in rules:
        if not isinstance(rule, kinds):
            text = repr(rule) if len(repr(rule)) <= 60 else f"a {type(rule).__name__}"
            raise InputError(
                f"{name}: {text} is not a limit: compare a quantity with known data, "
                "not with another quantity"
            )
        try:
            found.append(_anchored(rule, times, end) if isinstance(rule, Limit) else rule)
        except InputError as error:
            raise InputError(f"{name}: {error}") from None
    if not several:
        return (found[0].named(name),)
    owners = [
        "+".join(p.name for p in rule.subject.parts) if isinstance(rule, Limit) else str(i)
        for i, rule in enumerate(found)
    ]
    if len(set(owners)) < len(owners):
        owners = [str(i) for i in range(len(found))]
    return tuple(r.named(f"{name}[{o}]") for r, o in zip(found, owners, strict=True))


def _anchored(limit: Limit, times: tuple[Time, ...], end: Time) -> Limit:
    def known[T: Data | None](data: T) -> Data | None:
        return anchored(data, times, end) if data is not None else None

    subject = limit.subject
    if subject.added:
        subject = replace(subject, added=tuple(anchored(d, times, end) for d in subject.added))
    # Bounds on both sides that are one object prescribe a value.
    lower = known(limit.lower)
    upper = lower if limit.upper is limit.lower else known(limit.upper)
    return replace(limit, subject=subject, lower=lower, upper=upper, price=known(limit.price))
