"""What is known about a watercourse before the start of a schedule."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise

from ._clock import Clock, Time, moment
from ._errors import InputError
from ._json import Json
from .inputs import Steps, held
from .quantities import Part, Quantity
from .tables import Series

type Past = float | Steps | Series
"""The course of a quantity until the start.

* A number has been constant for a long time.
* A mapping `{time: value}` holds each value from its time on. The past before the
  first time is unknown. For a storage, straight lines join the values.
* A `Series` is read like the mapping of its times to its values.
"""

_LONG = 8760.0
"""Hours for which a constant past reaches back: one year."""


@dataclass(frozen=True)
class Record:
    """A past that the core wrote, on the clock of the schedule that it comes from."""

    clock: Clock
    times: tuple[float, ...]
    values: tuple[Json, ...]


class State:
    """Storage at the start, and the past of machines, rivers and gates.

    ```python
    State({lake.storage: 3.1e6, g1.power: 18.0, bypass.flow: {ten: 4.0, eleven: 5.0}}, time=noon)
    ```

    A schedule starts at the time of the state, also within a forecast that began
    earlier. A state without a time belongs to the start of the forecast.

    Every reservoir needs a storage. A unit without any past has just been stopped,
    a river without one was dry, and a gate without one may move freely at first. A limit that
    looks back on arrivals needs those before the start as `arrival`.
    """

    def __init__[Q: Quantity](self, values: Mapping[Q, Past], *, time: Time | None = None) -> None:
        self._values: dict[tuple[str, Part], Past | Record] = {}
        self._limits: dict[str, Record] = {}
        self._previous_hours: float | None = None
        self.time: Time | None = moment(time) if time is not None else None
        """When the watercourse is in this state."""
        for quantity, value in values.items():
            if not _states(quantity):
                raise InputError(
                    f"a state gives storage, flow, arrival, power, running or opening, "
                    f"each of one object, not {quantity!r}"
                )
            self._values[quantity._subject.kind, quantity._subject.parts[0]] = value

    @classmethod
    def _recorded(
        cls,
        time: Time | None,
        values: Mapping[tuple[str, Part], Past | Record],
        limits: Mapping[str, Record],
        previous_hours: float | None,
    ) -> State:
        state = cls({}, time=time)
        state._values = dict(values)
        state._limits = dict(limits)
        state._previous_hours = previous_hours
        return state

    def _gives(self, quantity: Quantity) -> bool:
        subject = quantity._subject
        return (subject.kind, subject.parts[0]) in self._values

    def __or__[Q: Quantity](self, values: Mapping[Q, Past]) -> State:
        """The same state with other values, such as measurements.

        Each value replaces the whole past of its quantity.

        ```python
        schedule.state_at(noon) | {lake.storage: measured}
        ```
        """
        changed = State(values)
        return State._recorded(
            self.time,
            {**self._values, **changed._values},
            self._limits,
            self._previous_hours,
        )

    def __repr__(self) -> str:
        known = ", ".join(f"{part.name}.{kind}" for kind, part in self._values)
        return f"State({known}{f' at {self.time}' if self.time is not None else ''})"


def _states(quantity: Quantity) -> bool:
    seen = quantity._subject
    plain = seen.window is None and seen.measure == "value" and not seen.added
    return plain and len(seen.parts) == 1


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
        given = held(past, self.clock, ())
        known = [(t, v) for t, v in zip(given.times, given.values, strict=True) if t < self.start]
        if not known:
            raise InputError(f"{part.name}.{kind}: the past needs a time before the start")
        times, values = zip(*known, strict=True)
        return History((*times, self.start), values)

    def storage(self, part: Part) -> tuple[float, History]:
        """Storage at the start, and its past as straight lines."""
        past = self.state._values.get(("storage", part))
        if past is None:
            raise InputError(f"the state needs {part.name}.storage")
        if isinstance(past, (int, float)):
            self._used.add(("storage", part))
            return float(past), History()
        if isinstance(past, Record):
            history = self.get("storage", part)
            last = history.last
            assert isinstance(last, (int, float))
            return float(last), history if len(history.times) > 1 else History()
        pairs = zip(past.times, past, strict=True) if isinstance(past, Series) else past.items()
        points = {self.clock.hours(t): float(v) for t, v in pairs}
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

    def limit(self, name: str) -> History:
        record = self.state._limits.get(name)
        return self.recorded(record) if record else History()

    def unused(self) -> list[str]:
        """Quantities of the state that no component has."""
        return [f"{p.name}.{kind}" for kind, p in self.state._values if (kind, p) not in self._used]
