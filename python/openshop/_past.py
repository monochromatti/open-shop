"""What is known about a watercourse before the start of a schedule."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise

from ._clock import Clock
from ._errors import InputError
from ._json import Json
from .expected import A_YEAR, Dated, DatedColumn, Expected, Held, by_hour, points
from .quantities import Observation, Part

type Past = Dated | DatedColumn
"""The course of a quantity until the start.

* A number has been constant for a long time.
* A mapping `{time: value}` holds each value from its time on. The past before the
  first time is unknown. For a storage or level, straight lines join the values.
* A `Series`, or one of pandas with dates, is read like the mapping of its times to
  its values.
"""

_JUST_NOW = 1 / 3600
"""Hours for which a state has lasted that is observed at the start: one second."""


def observed(quantity: object) -> tuple[str, Part]:
    """What is observed of which object."""
    if isinstance(quantity, Observation):
        seen = quantity._subject
        if seen.window is None and seen.measure == "value" and not seen.added:
            if len(seen.parts) == 1:
                return seen.kind, seen.parts[0]
    elif isinstance(quantity, Expected):
        raise InputError(f"{quantity!r} comes from outside: use expect")
    raise InputError(
        "one can observe the storage, level, flow, arrival, power, running or opening "
        f"of one object, not {quantity!r}"
    )


@dataclass(frozen=True)
class History:
    """A past in hours that ends at the last time. Without times, nothing is known.

    A value is constant in its interval, or states the ends of a straight line, or the
    coefficients of the polynomial that the core uses.
    """

    times: tuple[float, ...] = ()
    values: tuple[Json, ...] = ()

    @classmethod
    def steps(cls, values: Mapping[float, float], end: float) -> History:
        """Values that each hold until the next time, without those that change nothing."""
        pieces = list(values.items())
        kept = [p for i, p in enumerate(pieces) if i == 0 or p[1] != pieces[i - 1][1]]
        return cls((*(t for t, _ in kept), end), tuple(v for _, v in kept))

    @classmethod
    def lines(cls, values: Mapping[float, float]) -> History:
        """Values that straight lines join."""
        return cls(tuple(values), tuple([a, b] for a, b in pairwise(values.values())))

    def json(self) -> dict[str, Json]:
        return {"times": self.times, "values": self.values}

    def reaches(self, time: float) -> bool:
        return bool(self.times) and self.times[0] <= time

    def at(self, time: float) -> float:
        for (a, b), value in zip(pairwise(self.times), self.values, strict=True):
            if a <= time < b and isinstance(value, (int, float)):
                return value
        raise InputError("a sum of past flows needs constant values")

    def followed_by(self, later: History) -> History:
        """This past until the later one begins, and that one from then on."""
        if not later.times or not self.reaches(later.times[0]):
            return later
        first = later.times[0]
        kept = [(t, v) for t, v in zip(self.times, self.values, strict=False) if t < first]
        if not kept:
            return later
        # A line or polynomial is not cut, and gives way as a whole.
        whole = first in self.times or isinstance(kept[-1][1], (int, float))
        if not whole:
            return later
        times, values = zip(*kept, strict=True)
        return History((*times, *later.times), (*values, *later.values))

    def merged(self) -> History:
        """Without times at which a constant value does not change."""
        kept = [
            k
            for k, v in enumerate(self.values)
            if k == 0 or v != self.values[k - 1] or not isinstance(v, (int, float))
        ]
        times = (*(self.times[k] for k in kept), *self.times[-1:])
        return History(times, tuple(self.values[k] for k in kept))

    def shifted(self, hours: float, end: float) -> History:
        """On a clock that is `hours` ahead. The end is given, whatever the rounding."""
        return History((*(t + hours for t in self.times[:-1]), end), self.values)


def summed(terms: Sequence[History], added: Sequence[Held]) -> History:
    """Past of a sum of flows, as far back as all of them are known."""
    if not all(term.times for term in terms):
        return History()
    end = terms[0].times[-1]
    first = max(*(term.times[0] for term in terms), *(flow.times[0] for flow in added), -math.inf)
    if first >= end:
        return History()
    changes = {t for term in terms for t in term.times} | {t for flow in added for t in flow.times}
    edges = sorted({first, *(t for t in changes if first < t < end)})
    sums = {
        t: math.fsum([*(term.at(t) for term in terms), *(flow.at(t) or 0.0 for flow in added)])
        for t in edges
    }
    return History.steps(sums, end)


def output_while(output: History, scheduled: History, states: History) -> History | None:
    """Past flow or power of a unit whose states were others than scheduled.

    A stopped unit has neither flow nor power. What a unit did that ran against the
    schedule is unknown, and then so is its past.
    """
    values: dict[float, float] = {}
    first, end = output.times[0], output.times[-1]
    changes = {*output.times, *scheduled.times, *states.times}
    for t in sorted({first, *(t for t in changes if first < t < end)}):
        planned = scheduled.at(t) if scheduled.reaches(t) else 1.0
        running = states.at(t) if states.reaches(t) else planned
        if running and not planned:
            return None
        values[t] = output.at(t) if running else 0.0
    return History.steps(values, end)


@dataclass(frozen=True)
class Record:
    """A past that a schedule left, on the clock of that schedule."""

    clock: Clock
    history: History
    corrected: bool = False
    """Whether an observation has changed its end."""

    def then(self, course: Past) -> Record:
        """The same past with observed values from their first time on."""
        end = self.history.times[-1]
        if isinstance(course, (int, float)):
            later = {end - _JUST_NOW: float(course)}
        else:
            later = {t: v for t, v in by_hour(course, self.clock).items() if t < end}
        if not later:
            raise InputError("the past needs a time before the start")
        history = self.history.followed_by(History.steps(later, end)).merged()
        return self if history == self.history else Record(self.clock, history, corrected=True)


class Observed:
    """Storage at the start, and the past of machines, rivers and gates."""

    def __init__(
        self,
        values: Mapping[tuple[str, Part], Past | Record] | None = None,
        previous_hours: float | None = None,
        *,
        continued: bool = False,
    ) -> None:
        self.values = dict(values or {})
        self.previous_hours = previous_hours
        """Length of the last operating interval before the start."""
        self.continued = continued
        """Whether a schedule has been carried out before the start."""

    def described(self) -> list[tuple[str, str]]:
        rows = []
        for (kind, part), past in self.values.items():
            name = f"{part.name}.{'arrival' if part.arriving else kind}"
            if not isinstance(past, Record):
                rows.append((name, _latest(past)))
            elif past.corrected:
                since = past.clock.time(past.history.times[-2])
                last = _last(past.history)
                rows.append((name, f"as scheduled, then {last:g} from {since}"))
            elif kind == "storage":
                rows.append((name, f"{_last(past.history):g}"))
        return [*rows, ("all else", "as scheduled")] if self.continued else rows

    def corrected(self, observations: Mapping[tuple[str, Part], Past]) -> Observed:
        """Observations replace the past of their quantities, or its end after a schedule."""
        known = dict(self.values)
        previous = self.previous_hours
        for (kind, part), course in observations.items():
            past = known.get((kind, part))
            state = kind in ("running", "opening")
            constant = isinstance(course, (int, float)) and not state
            if not isinstance(past, Record) or kind == "storage" or constant:
                known[kind, part] = course
                continue
            try:
                after = past.then(course)
            except InputError as error:
                raise InputError(f"{part.name}.{kind}: {error}") from None
            known[kind, part] = after
            if kind != "running" or after is past:
                continue
            # A change within the last interval shortens it: its means limit the rates.
            since = after.history.times[-1] - after.history.times[-2]
            previous = since if previous is None else min(previous, since)
            for other in ("flow", "power"):
                output = known.get((other, part))
                if (other, part) in observations or not isinstance(output, Record):
                    continue
                done = output_while(output.history, past.history, after.history)
                if done is None:
                    del known[other, part]
                elif done != output.history:
                    known[other, part] = Record(output.clock, done, corrected=True)
        return Observed(known, previous, continued=self.continued)


def _last(history: History) -> float:
    value = history.values[-1]
    last = value[-1] if isinstance(value, (list, tuple)) else value
    assert isinstance(last, (int, float))
    return float(last)


def _latest(past: Past) -> str:
    """The last value and its time, which can be long before the start."""
    if isinstance(past, (int, float)):
        return f"{past:g}"
    known = points(past) or []
    time, value = max(known, key=lambda row: Clock.starting(known[0][0]).hours(row[0]))
    return f"{value:g} from {time}"


class Histories:
    """What is observed, on the clock of a case that starts at `start`, in hours."""

    def __init__(self, state: Observed, clock: Clock, start: float) -> None:
        self.state, self.clock, self.start = state, clock, start

    def get(self, kind: str, part: Part) -> History:
        """The past of a quantity: steps, or straight lines for a storage."""
        past = self.state.values.get((kind, part))
        if past is None:
            return History()
        if isinstance(past, Record):
            origin = past.clock.origin
            shift = self.clock.hours(origin) if origin is not None else 0.0
            return past.history.shifted(shift, self.start)
        if isinstance(past, (int, float)):
            if kind == "storage":
                return History()
            return History((self.start - A_YEAR, self.start), (float(past),))
        lines = kind == "storage"
        name = f"{part.name}.{kind}"
        try:
            known = by_hour(past, self.clock)
        except InputError as error:
            raise InputError(f"{name}: {error}") from None
        known = {t: v for t, v in known.items() if t < self.start or (lines and t == self.start)}
        if not known:
            raise InputError(f"{name}: the past needs a time before the start")
        if not lines:
            return History.steps(known, self.start)
        # The last level measured is that at the start.
        known[self.start] = list(known.values())[-1]
        return History.lines(known) if len(known) > 1 else History()

    def storage(self, part: Part) -> float:
        """Storage at the start, m³."""
        past = self.state.values[("storage", part)]
        if isinstance(past, (int, float)):
            return float(past)
        history = self.get("storage", part)
        if history.times:
            return _last(history)
        assert not isinstance(past, Record)
        return by_hour(past, self.clock)[self.start]
