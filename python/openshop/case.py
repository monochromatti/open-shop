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
from ._clock import Clock, Duration, Time, moment, seconds, times
from ._core_case import CoreCase, Network, explain, levels
from ._errors import InputError, NoSolutionError, choices
from ._expectations import Expectations
from ._json import Json
from ._limits import AtMostOne, Limit, Rule, WaitAfterClosing
from ._past import Histories, Observed, Past, observed
from .components import OutsideLevel, Reservoir, River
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
    points,
)
from .quantities import (
    Allocation,
    At,
    Between,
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
    _observed: Observed = field(default_factory=Observed)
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
        clock = Clock.starting(start)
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

        What is observed says how it was, not how it will be. The solver may start the
        unit again at once, unless a limit such as `g1.running <= {noon: 0, evening: 1}`
        says how long it is out.
        """
        lakes = {lake.name: lake for lake in self._network.reservoirs}
        known = _observable(self._network)
        names = [f"{p.name}.{'arrival' if p.arriving else kind}" for kind, p in known]
        found: dict[tuple[str, Part], Past] = {}
        for quantity, past in values.items():
            kind, part = observed(quantity)
            if (kind, part) not in known:
                raise InputError(f"cannot observe {quantity!r}; {choices(repr(quantity), names)}")
            course = _past(quantity, past)
            if kind == "level":
                kind, course = "storage", _storage(lakes[part.name], course)
            if (kind, part) in found:
                raise InputError(f"{part.name}: give either its level or its storage")
            found[kind, part] = course
        return replace(self, _observed=self._observed.corrected(found))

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
        `available[g1]`. Limits whose names come from a table are given as `**limits`.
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

        The start of the case moves to `at`, which by default is where it is. That may
        also be the end of the schedule, such as when each day has one of its own. All that
        was observed before gives way to what the schedule has done. The solver first
        tries to improve on the rest of the schedule. Where the schedule itself starts,
        nothing has been done, and that is all that it is used for.

        ```python
        base.continue_from(morning, at=noon).observe({lake.level: 97.5}).solve()
        ```
        """
        ours, theirs = (_observable(network) for network in (self._network, schedule._network))
        if ours != theirs:
            raise InputError("the schedule is one of another watercourse")
        now = moment(at) if at is not None else self.start
        clock = Clock.starting(self.start)
        hour = clock.hours(now)
        if not clock.hours(self.start) - 1e-9 <= hour < clock.hours(self.end):
            raise InputError(f"{now} lies outside the case, {self.start} to {self.end}")
        if abs(hour - clock.hours(schedule.start)) < 1e-9 and now == self.start:
            return replace(self, _earlier=schedule)
        edges = [clock.hours(schedule._clock.time(t)) for t in schedule._grid]
        if not any(abs(hour - t) < 1e-9 for t in edges[1:]):
            raise InputError(
                f"{now} is not between two intervals of the schedule, "
                f"which goes from {schedule.start} to {schedule.end}"
            )
        later = (t for t in self.times if clock.hours(t) > hour + 1e-9)
        # After its end, a schedule has no decisions to start from.
        earlier = schedule if hour < edges[-1] - 1e-9 else None
        return replace(
            self, times=(now, *later), _observed=schedule._observed_at(now), _earlier=earlier
        )

    # What to do with it

    def validate(self) -> Self:
        """Check everything that `solve` would refuse, without solving.

        Raises:
            InputError: Something is missing, malformed or inconsistent.
        """
        case, _ = self._for_core()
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
        case, core = self._for_core()
        earlier, shift = self._earlier, 0.0
        if earlier is not None and earlier._clock.origin is not None:
            shift = core.expected.clock.hours(earlier._clock.origin)
        solution = _native.solve(
            json.dumps(case),
            seconds=seconds(time_limit),
            gap=gap,
            accuracy=json.dumps(asdict(accuracy)) if accuracy is not None else None,
            start=earlier._solution if earlier is not None else None,
            shift=shift,
        )
        schedule = Schedule(solution, core)
        if not schedule.verified:
            # The core falls back on where it started, such as an earlier schedule.
            raise NoSolutionError(f"no schedule was found that keeps every limit: {schedule!r}")
        return schedule

    def simulate[D: Decision](self, decisions: Mapping[D, Values]) -> Schedule:
        """Simulate given decisions without optimizing them.

        They state the flow of every unit and of every river that starts at a
        reservoir, and the opening of every gate. A reserve that is left out is 0.
        The flow of a river includes its natural inflow.
        A unit runs while its flow is positive, unless `running` is stated.
        The result need not keep the limits; see `Schedule.violations`.
        """
        case, core = self._for_core()
        expected = core.expected
        starts = expected.starts
        stated: dict[tuple[str, Part], list[float]] = {}
        for quantity, data in decisions.items():
            name = repr(quantity)
            steps = _dated(name, data, self.times, self.end)
            _cover(name, steps, expected.clock, starts[0], expected.end)
            values = explain(name, lambda steps=steps: expected.held(steps))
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

        def released(river: River) -> list[float]:
            """What is let out of the reservoir, beside the natural inflow."""
            if not isinstance(river.source, Reservoir):
                return idle
            flow = take("flow", Part("river", river.name))
            out = [q - own for q, own in zip(flow, expected[river.inflow], strict=True)]
            if min(out) < -1e-6:
                raise InputError(f"{river.name}.flow is less than its natural inflow")
            return [max(0.0, q) for q in out]

        controls: dict[str, Json] = {
            "unit_flow": flows,
            "commitment": [[v > 0 for v in row] for row in running],
            "river_withdrawal": [released(river) for river in w.rivers],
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
        return Schedule(solution, core)

    def _for_core(self) -> tuple[dict[str, Json], CoreCase]:
        self._complete()
        expected = Expectations(self.times, self.end, self._expected)
        past = Histories(self._observed, expected.clock, expected.starts[0])
        core = CoreCase(self._network, expected, past)
        rules = [rule for group in self._limits.values() for rule in group]
        return core.json(PRICE, rules, self._terminal()), core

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
        unseen = [
            f"{lake.name}.level"
            for lake in lakes
            if ("storage", lake.storage._subject.parts[0]) not in self._observed.values
        ]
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
        """Refuse series that do not cover the case, whose gaps would do nothing or hold."""
        clock = Clock.starting(self.start)
        start, end = clock.hours(self.start), clock.hours(self.end)
        for key, values in self._expected.items():
            _cover(repr(key), values, clock, start, end)
            if isinstance(values, Series) or (known := points(values)) is None:
                continue
            name = repr(key)
            hours = sorted(explain(name, lambda k=known: [clock.hours(t) for t, _ in k]))
            if not hours:
                raise InputError(f"{name}: there are no values")
            if hours[0] > start + 1e-9:
                raise InputError(
                    f"{key!r}: the first value is from {clock.time(hours[0])}, "
                    f"but the case starts {self.start}"
                )
            # Steps hold their last value, but a mapping of prices has one for each time.
            until = 2 * hours[-1] - hours[-2] if key == PRICE and len(hours) > 1 else end
            if until < end - 1e-9:
                raise InputError(
                    f"{key!r}: known until {clock.time(until)}, but the case ends {self.end}"
                )
        for rule in (rule for rules in self._limits.values() for rule in rules):
            if not isinstance(rule, Limit):
                continue
            match rule.subject.window:
                case At(time):
                    a = b = clock.hours(time)
                case Between(first, last):
                    a, b = max(start, clock.hours(first)), min(end, clock.hours(last))
                case _:
                    a, b = start, end
            for values in (rule.lower, rule.upper, rule.price, *rule.subject.added):
                if isinstance(values, Series):
                    _cover(rule.name, values, clock, a, b)
                elif isinstance(values, Mapping) and (known := points(values)) is not None:
                    if (
                        explain(
                            rule.name,
                            lambda k=known: min((clock.hours(t) for t, _ in k), default=end),
                        )
                        >= end
                    ):
                        raise InputError(f"{rule.name}: its values begin after the case")

    # Showing it

    def _said(self) -> dict[str, list[tuple[str, str]]]:
        future = [("future_income", "from the water that is left")] if self._future else []
        return {
            "observe": self._observed.described(),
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


def _cover(name: str, values: Dated, clock: Clock, start: float, end: float) -> None:
    """Refuse a series that says nothing about some time from start to end."""
    if not isinstance(values, Series):
        return

    def cover() -> None:
        steps = sorted(
            (clock.hours(a), clock.hours(b)) for a, b in zip(values.times, values.ends, strict=True)
        )
        if not steps:
            raise InputError("there are no values")
        first, last = steps[0][0], steps[-1][1]
        if first > start + 1e-9:
            raise InputError(
                f"the first value is from {clock.time(first)}, but it is needed "
                f"from {clock.time(start)}"
            )
        if last < end - 1e-9:
            raise InputError(
                f"known until {clock.time(last)}, but it is needed until {clock.time(end)}"
            )
        for (_, a), (b, _) in pairwise(steps):
            if b > a + 1e-9 and a < end and b > start:
                raise InputError(
                    f"no value is known from {clock.time(a)} to {clock.time(b)}: fill the gap, or "
                    "give a mapping {time: value}, which holds each value until the next time"
                )

    explain(name, cover)


def _observable(network: Network) -> list[tuple[str, Part]]:
    w = network
    units = [Part("unit", unit.name) for plant in w.plants for unit in plant.units]
    return [
        *((kind, Part("reservoir", r.name)) for r in w.reservoirs for kind in ("level", "storage")),
        *((kind, unit) for unit in units for kind in ("running", "flow", "power")),
        *(("opening", Part("tunnel", t.name)) for t in w.tunnels if t._gate),
        *(("flow", Part("tunnel", t.name)) for t in w.tunnels),
        *(
            ("flow", Part("river", r.name, arriving))
            for r in w.rivers
            for arriving in (False, True)
        ),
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
    if isinstance(past, Real) and math.isfinite(past):
        return float(past)
    try:
        known = points(past)
    except InputError as error:
        raise InputError(f"{quantity!r}: {error}") from None
    if isinstance(past, (Real, Expected)) or known is None:
        raise InputError(f"{quantity!r}: observe one number, or a past with times, {{time: value}}")
    if not known or not all(math.isfinite(v) for _, v in known):
        raise InputError(f"{quantity!r}: a value is missing or not finite")
    if isinstance(past, Mapping):
        return cast(Past, dict(known))
    times, values = zip(*known, strict=True)
    return Series(times, times, values)


def _storage(lake: Reservoir, level: Past) -> Past:
    if isinstance(level, float):
        return lake._storage_at(level)
    if isinstance(level, Series):
        return replace(level, values=tuple(lake._storage_at(v) for v in level.values))
    return cast(Past, {t: lake._storage_at(v) for t, v in points(level) or []})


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
    if several and isinstance(getattr(given, "index", None), Iterable):
        # A series of pandas on the left compares its rows one by one.
        raise InputError(f"{name}: write the quantity first, as in station.power <= series")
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
