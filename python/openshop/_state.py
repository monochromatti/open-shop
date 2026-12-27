"""What is known about a watercourse before the start of a schedule."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise

from ._clock import Clock
from ._errors import InputError
from ._json import Json
from .expected import Dated, brief, dated, held
from .quantities import Level, Part, Quantity

type Past = Dated
"""The course of a quantity until the start.

* A number has been constant for a long time.
* A mapping `{time: value}` holds each value from its time on. The past before the
  first time is unknown. For a storage, straight lines join the values.
* A `Series` is read like the mapping of its times to its values.
"""

_LONG = 8760.0
"""Hours for which a constant past reaches back: one year."""

_JUST_NOW = 1 / 3600
"""Hours for which a state has lasted that is observed at the start: one second."""


@dataclass(frozen=True)
class Record:
    """A past that the core wrote, on the clock of the schedule that it comes from."""

    clock: Clock
    times: tuple[float, ...]
    values: tuple[Json, ...]
    corrected: bool = False
    """Whether an observation has changed its end."""

    def described(self) -> str:
        if not self.corrected:
            return "as scheduled"
        last = self.values[-1]
        since = self.clock.time(self.times[-2])
        return f"as scheduled, then {last:g} from {since}" if isinstance(last, (int, float)) else ""

    def then(self, course: Past) -> Record | None:
        """The same past with observed values from their first time on."""
        end = self.times[-1]
        if isinstance(course, (int, float)):
            return self.joined({end - _JUST_NOW: course})
        hours = {self.clock.hours(t): v for t, v in (dated(course) or {}).items()}
        return self.joined({t: v for t, v in sorted(hours.items()) if t < end})

    def joined(self, later: Mapping[float, float]) -> Record | None:
        """Values by hour that follow this past. `None` if they leave nothing of it."""
        if not later:
            raise InputError("the past needs a time before the start")
        first = min(later)
        kept = [(t, v) for t, v in zip(self.times, self.values, strict=False) if t < first]
        # A polynomial is not cut, and gives way as a whole.
        if not kept or not all(isinstance(v, (int, float)) for _, v in kept):
            return None
        pieces: list[tuple[float, Json]] = [*kept, *later.items()]
        steps = [p for i, p in enumerate(pieces) if i == 0 or p[1] != pieces[i - 1][1]]
        times, values = zip(*steps, strict=True)
        return Record(self.clock, (*times, self.times[-1]), values, corrected=True)


class State:
    """Storage at the start, and the past of machines, rivers and gates."""

    def __init__(self) -> None:
        self._values: dict[tuple[str, Part], Past | Record] = {}
        self._limits: dict[str, Record] = {}
        self._previous_hours: float | None = None
        self._scheduled: dict[tuple[str, Part], Record] = {}
        """What the schedule did, where an observation has changed it."""

    @classmethod
    def recorded(
        cls,
        values: Mapping[tuple[str, Part], Past | Record],
        limits: Mapping[str, Record],
        previous_hours: float | None,
    ) -> State:
        state = cls()
        state._values = dict(values)
        state._limits = dict(limits)
        state._previous_hours = previous_hours
        return state

    def gives(self, quantity: Quantity) -> bool:
        subject = quantity._subject
        return (subject.kind, subject.parts[0]) in self._values

    def described(self) -> list[tuple[str, str]]:
        return [
            (
                f"{part.name}.{'arrival' if part.arriving else kind}",
                past.described() if isinstance(past, Record) else brief(past),
            )
            for (kind, part), past in self._values.items()
        ]

    def corrected(self, observed: Mapping[tuple[str, Part], Past]) -> State:
        """Observations replace the past of their quantities, or its end after a schedule."""
        known = dict(self._values)
        previous = self._previous_hours
        for (kind, part), course in observed.items():
            past = known.get((kind, part))
            if not isinstance(past, Record) or kind == "storage":
                known[kind, part] = course
                continue
            number = isinstance(course, (int, float))
            if number and kind not in ("running", "opening"):
                known[kind, part] = course
                continue
            try:
                after = past.then(course)
            except InputError as error:
                raise InputError(f"{part.name}.{kind}: {error}") from None
            known[kind, part] = course if after is None else after
            if kind != "running" or after is None or after.values == past.values:
                continue
            # The time of the change bounds the last interval, whose means limit the rates.
            since = after.times[-1] - after.times[-2]
            previous = since if previous is None else min(previous, since)
            for other in ("flow", "power"):
                output = known.get((other, part))
                if (other, part) in observed or not isinstance(output, Record):
                    continue
                stopped = output.joined({after.times[-2]: 0.0}) if after.values[-1] == 0 else None
                if stopped is None:
                    del known[other, part]  # Nobody has said what a started unit does.
                else:
                    known[other, part] = stopped
        state = State.recorded(known, self._limits, previous)
        state._scheduled = dict(self._scheduled)
        for key, past in self._values.items():
            if isinstance(past, Record) and known.get(key) is not past:
                state._scheduled.setdefault(key, past)
        return state


def observed(quantity: Quantity | Level) -> tuple[str, Part]:
    """What is observed of which object."""
    seen = quantity._subject
    plain = seen.window is None and seen.measure == "value" and not seen.added
    if not plain or len(seen.parts) != 1:
        raise InputError(
            "one can observe the storage, level, flow, arrival, power, running or opening "
            f"of one object, not {quantity!r}"
        )
    return seen.kind, seen.parts[0]


@dataclass(frozen=True)
class History:
    """A past in hours that ends at the start. Without times, nothing is known."""

    times: tuple[float, ...] = ()
    values: tuple[Json, ...] = ()

    def json(self) -> dict[str, Json]:
        return {"times": self.times, "values": self.values}

    @property
    def last(self) -> Json:
        value = self.values[-1]
        return value if isinstance(value, (int, float)) else _numbers(value)[-1]

    def reaches(self, time: float) -> bool:
        return bool(self.times) and self.times[0] <= time

    def at(self, time: float) -> float:
        for (a, b), value in zip(pairwise(self.times), self.values, strict=True):
            if a <= time < b and isinstance(value, (int, float)):
                return value
        raise InputError("a sum of past flows needs constant values")


def _numbers(value: Json) -> list[float]:
    if isinstance(value, list):
        return [v for v in value if isinstance(v, (int, float))]
    return []


class Histories:
    """The state on the clock of a case that starts at `start`, in hours."""

    def __init__(self, state: State, clock: Clock, start: float) -> None:
        self.state, self.clock, self.start = state, clock, start
        self._used: set[tuple[str, Part]] = set()

    def get(self, kind: str, part: Part) -> History:
        """The past of a quantity, held between its times."""
        past = self.state._values.get((kind, part))
        self._used.add((kind, part))
        if past is None:
            return History()
        if isinstance(past, Record):
            return self.recorded(past)
        if isinstance(past, (int, float)):
            return History((self.start - _LONG, self.start), (float(past),))
        given = held(past, self.clock)
        known = [(t, v) for t, v in zip(given.times, given.values, strict=True) if t < self.start]
        if not known:
            raise InputError(f"{part.name}.{kind}: the past needs a time before the start")
        times, values = zip(*known, strict=True)
        return History((*times, self.start), values)

    def storage(self, part: Part) -> tuple[float, History]:
        """Storage at the start, and its past as straight lines."""
        past = self.state._values.get(("storage", part))
        if past is None:
            raise InputError(f"the case does not observe {part.name}.storage")
        if isinstance(past, (int, float)):
            self._used.add(("storage", part))
            return float(past), History()
        if isinstance(past, Record):
            history = self.get("storage", part)
            last = history.last
            assert isinstance(last, (int, float))
            return float(last), history if len(history.times) > 1 else History()
        given = dated(past) or {}
        points = {self.clock.hours(t): v for t, v in given.items()}
        self._used.add(("storage", part))
        points = {t: points[t] for t in sorted(points) if t <= self.start}
        if not points:
            raise InputError(f"{part.name}.storage: the past needs a time until the start")
        last = list(points.values())[-1]
        if len(points) == 1:
            return last, History()
        points[self.start] = last
        lines = tuple([a, b] for a, b in pairwise(points.values()))
        return last, History(tuple(points), lines)

    def recorded(self, record: Record) -> History:
        origin = record.clock.origin
        shift = self.clock.hours(origin) if origin is not None else 0.0
        times = tuple(t + shift for t in record.times)
        # The end is the start of the case, whatever the rounding of the shift.
        return History((*times[:-1], self.start), record.values)

    def limit(self, name: str, parts: Sequence[Part]) -> History:
        """Past flow of a limit, with the difference that observations make."""
        record = self.state._limits.get(name)
        if record is None:
            return History()
        past = self.recorded(record)
        changes = [
            (self.recorded(self.state._scheduled["flow", part]), self.get("flow", part))
            for part in parts
            if ("flow", part) in self.state._scheduled
        ]
        if not changes:
            return past
        terms = [past, *(history for pair in changes for history in pair)]
        if not all(term.times for term in terms):
            return History()
        first = max(term.times[0] for term in terms)
        edges = sorted({t for term in terms for t in term.times if t >= first})
        values = [
            past.at(t) + math.fsum(new.at(t) - old.at(t) for old, new in changes)
            for t in edges[:-1]
        ]
        return History(tuple(edges), tuple(values))

    def unused(self) -> list[str]:
        """Observed quantities that no component has."""
        return [f"{p.name}.{kind}" for kind, p in self.state._values if (kind, p) not in self._used]
