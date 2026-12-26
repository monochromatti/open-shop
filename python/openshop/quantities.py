"""Quantities that a schedule decides: flow, power, storage, level and states.

A component has its quantities as attributes, such as `lake.storage`. The same
expression limits a quantity before the solve, reads it from a schedule, states
its past and prescribes it in a simulation.

Each class has the methods that the solver supports for that quantity. There is
no `mean` of a storage and no `rate` of an on/off state.
"""

from __future__ import annotations

import functools
import operator
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Literal, cast, overload

import polars as pl

from ._data import Data, Duration, Time, scale
from ._limits import (
    ConditionalLimit,
    HeadLimit,
    Limit,
    OperatingLimit,
    PriceableLimit,
)

type Kind = Literal["flow", "power", "storage", "level", "head", "opening", "open_gates", "running"]
type Measure = Literal["value", "rate", "change", "range"]
type Partial = Literal["error", "clip", "drop"]
"""What to do with a period that reaches outside the known time."""


@dataclass(frozen=True)
class Part:
    """One object that carries, stores or switches something."""

    group: Literal["unit", "plant", "tunnel", "river", "reservoir", "boundary"]
    name: str
    arriving: bool = False


@dataclass(frozen=True)
class Always:
    """At every moment."""


@dataclass(frozen=True)
class Every:
    """Each calendar period of a given length."""

    length: Duration
    partial: Partial


@dataclass(frozen=True)
class Between:
    """One period."""

    start: Time
    end: Time


@dataclass(frozen=True)
class Rolling:
    """Every window of a given length."""

    length: Duration


@dataclass(frozen=True)
class At:
    """One moment."""

    time: Time


type Window = Always | Every | Between | Rolling | At


@dataclass(frozen=True)
class Subject:
    """What an expression says: a sum over objects, and how it is observed."""

    kind: Kind
    parts: tuple[Part, ...]
    measure: Measure = "value"
    window: Window | None = None
    amount: bool = False
    """The amount in each window, in m³ or MWh, in place of the mean."""
    added: tuple[Data, ...] = field(default=(), compare=False)
    """Known flow in m³/s that counts in the sum."""

    @property
    def key(self) -> tuple[Subject, tuple[int, ...]]:
        """Equal for equal subjects. Known data, which may be a table, is told by identity."""
        return (self, tuple(id(data) for data in self.added))

    def __repr__(self) -> str:
        if self.kind == "head":
            text = " - ".join(f"{p.name}.level" for p in self.parts)
        else:
            name = "is_open" if self.kind == "open_gates" else self.kind
            terms = [f"{p.name}.{'arrival' if p.arriving else name}" for p in self.parts]
            text = " + ".join([*terms, *("known flow" for _ in self.added)])
        match self.window:
            case None:
                verb, how = "", ""
            case Always():
                verb, how = "always", ""
            case At(time):
                verb, how = "at", f"{time}"
            case Every(length, _):
                verb, how = "mean", f"every={length}"
            case Rolling(length):
                verb, how = "mean", f"rolling={length}"
            case Between(start, end):
                verb, how = "mean", f"between=({start}, {end})"
        if self.measure != "value":
            verb = self.measure
        elif self.amount:
            verb = "total"
        if not verb:
            return text
        return f"({text}).{verb}({how})" if " " in text else f"{text}.{verb}({how})"


class Observation[L: Limit]:
    """A quantity, seen in windows of time. Compare it with known data to limit it."""

    # An array on the left would otherwise compare its elements one by one.
    __array_ufunc__ = None

    def __init__(self, subject: Subject, limit: type[L]) -> None:
        self._subject = subject
        self._limit = limit

    def __le__(self, bound: Data) -> L:
        return self._limit(self._subject, None, bound)

    def __ge__(self, bound: Data) -> L:
        return self._limit(self._subject, bound, None)

    def between(self, lower: Data, upper: Data) -> L:
        """Keep the quantity between two bounds."""
        return self._limit(self._subject, lower, upper)

    @overload
    def __eq__(self, other: Observation[Limit]) -> bool: ...
    @overload
    def __eq__(self, other: Data) -> L: ...
    @overload
    def __eq__(self, other: object) -> bool: ...
    def __eq__(self, other: object) -> L | bool:
        """Prescribe a value. Two expressions are equal if they say the same."""
        if isinstance(other, Observation):
            return self._subject.key == other._subject.key
        if isinstance(other, (int, float, Sequence, Mapping, pl.Series, pl.Expr)) or hasattr(
            other, "__array__"
        ):
            value = cast(Data, other)
            return self._limit(self._subject, value, value)
        return NotImplemented

    def __hash__(self) -> int:
        return hash(self._subject)

    def __repr__(self) -> str:
        return repr(self._subject)

    def _seen(self, measure: Measure, window: Window | None, *, amount: bool = False) -> Subject:
        return replace(self._subject, measure=measure, window=window, amount=amount)


class AtMost[L: Limit]:
    """A nonnegative size, which can only have a greatest value."""

    def __init__(self, observation: Observation[L], *, both: bool) -> None:
        self._observation = observation
        self._both = both

    def __le__(self, bound: Data) -> L:
        if self._both:
            return self._observation.between(scale(bound, -1.0), bound)
        return self._observation <= bound

    def __repr__(self) -> str:
        return f"abs({self._observation!r})" if self._both else repr(self._observation)


class Change[L: Limit](Observation[L]):
    """A change, positive when the quantity increases. `abs` gives its size."""

    def __abs__(self) -> AtMost[L]:
        return AtMost(self, both=True)


def _window(
    every: Duration | None,
    rolling: Duration | None,
    between: tuple[Time, Time] | None,
    partial: Partial,
) -> Window:
    if every is not None and rolling is None and between is None:
        return Every(every, partial)
    if rolling is not None and every is None and between is None:
        return Rolling(rolling)
    if between is not None and every is None and rolling is None:
        return Between(*between)
    raise TypeError("give one of every, rolling and between")


class _Carried(Observation[OperatingLimit]):
    """Flow or power. Without a window, its mean in each operating interval."""

    def always(self) -> Observation[ConditionalLimit]:
        """The value at every moment. For flow, only that of one object."""
        return Observation(self._seen("value", Always()), ConditionalLimit)

    @overload
    def mean(
        self, *, every: Duration, partial: Partial = "error"
    ) -> Observation[PriceableLimit]: ...
    @overload
    def mean(self, *, rolling: Duration) -> Observation[Limit]: ...
    @overload
    def mean(self, *, between: tuple[Time, Time]) -> Observation[PriceableLimit]: ...
    def mean(
        self,
        *,
        every: Duration | None = None,
        rolling: Duration | None = None,
        between: tuple[Time, Time] | None = None,
        partial: Partial = "error",
    ) -> Observation[PriceableLimit] | Observation[Limit]:
        """The mean in each calendar period, any window of a length, or one period."""
        window = _window(every, rolling, between, partial)
        subject = self._seen("value", window)
        if rolling is not None:
            return Observation(subject, Limit)
        return Observation(subject, PriceableLimit)

    @overload
    def total(
        self, *, every: Duration, partial: Partial = "error"
    ) -> Observation[PriceableLimit]: ...
    @overload
    def total(self, *, rolling: Duration) -> Observation[Limit]: ...
    @overload
    def total(self, *, between: tuple[Time, Time]) -> Observation[PriceableLimit]: ...
    def total(
        self,
        *,
        every: Duration | None = None,
        rolling: Duration | None = None,
        between: tuple[Time, Time] | None = None,
        partial: Partial = "error",
    ) -> Observation[PriceableLimit] | Observation[Limit]:
        """The amount in each window: m³ of water or MWh of energy."""
        window = _window(every, rolling, between, partial)
        subject = self._seen("value", window, amount=True)
        if rolling is not None:
            return Observation(subject, Limit)
        return Observation(subject, PriceableLimit)

    def rate(self) -> Change[ConditionalLimit]:
        """The change per hour, between the middles of two operating intervals."""
        return Change(self._seen("rate", None), ConditionalLimit)

    @overload
    def change(self) -> Change[OperatingLimit]: ...
    @overload
    def change(self, *, every: Duration, partial: Partial = "error") -> Change[PriceableLimit]: ...
    @overload
    def change(self, *, rolling: Duration) -> Change[Limit]: ...
    def change(
        self,
        *,
        every: Duration | None = None,
        rolling: Duration | None = None,
        partial: Partial = "error",
    ) -> Change[OperatingLimit] | Change[PriceableLimit] | Change[Limit]:
        """The mean less that of the window before."""
        if every is None and rolling is None:
            return Change(self._seen("change", None), OperatingLimit)
        window = _window(every, rolling, None, partial)
        if rolling is None:
            return Change(self._seen("change", window), PriceableLimit)
        return Change(self._seen("change", window), Limit)


class Flow(_Carried):
    """Flow in m³/s. Flows add up, also with known flow."""

    def __init__(self, parts: tuple[Part, ...], added: tuple[Data, ...] = ()) -> None:
        super().__init__(Subject("flow", parts, added=added), OperatingLimit)

    def __add__(self, other: Flow | float | pl.Series | pl.Expr) -> Flow:
        mine = self._subject
        if isinstance(other, Flow):
            return Flow(mine.parts + other._subject.parts, mine.added + other._subject.added)
        if isinstance(other, (int, float, pl.Series, pl.Expr)):
            return Flow(mine.parts, (*mine.added, other))
        return NotImplemented

    __radd__ = __add__

    def costs(self, price: Data) -> OperatingLimit:
        """Charge a price for each m³ that passes."""
        return (self <= 0.0).or_pay(price)


class Power(_Carried):
    """Power in MW. The power of pumps counts as positive."""

    def __init__(self, parts: tuple[Part, ...]) -> None:
        super().__init__(Subject("power", parts), OperatingLimit)

    def __add__(self, other: Power) -> Power:
        return Power(self._subject.parts + other._subject.parts)


class _Stored(Observation[Limit]):
    """Storage or level. Without a window, at every moment."""

    def at(self, time: Time) -> Observation[PriceableLimit]:
        """The value at one moment."""
        return Observation(self._seen("value", At(time)), PriceableLimit)

    def rate(self) -> Change[ConditionalLimit]:
        """The change per hour in each operating interval."""
        return Change(self._seen("rate", None), ConditionalLimit)

    @overload
    def change(self) -> Change[OperatingLimit]: ...
    @overload
    def change(self, *, every: Duration, partial: Partial = "error") -> Change[PriceableLimit]: ...
    @overload
    def change(self, *, between: tuple[Time, Time]) -> Change[PriceableLimit]: ...
    def change(
        self,
        *,
        every: Duration | None = None,
        between: tuple[Time, Time] | None = None,
        partial: Partial = "error",
    ) -> Change[OperatingLimit] | Change[PriceableLimit]:
        """The value at the end less that at the beginning."""
        if every is None and between is None:
            return Change(self._seen("change", None), OperatingLimit)
        window = _window(every, None, between, partial)
        return Change(self._seen("change", window), PriceableLimit)


@dataclass(frozen=True)
class WaterValue:
    """Income from stored water, as a constant plus a slope for each storage.

    `0.04 * lake.storage` values every m³ in the lake at 0.04.
    """

    slopes: tuple[tuple[Part, float], ...]
    constant: float = 0.0

    def __add__(self, other: WaterValue | float) -> WaterValue:
        if isinstance(other, (int, float)):
            return WaterValue(self.slopes, self.constant + other)
        if not isinstance(other, WaterValue):
            return NotImplemented
        slopes = dict(self.slopes)
        for part, slope in other.slopes:
            slopes[part] = slopes.get(part, 0.0) + slope
        return WaterValue(tuple(slopes.items()), self.constant + other.constant)

    __radd__ = __add__

    def __mul__(self, factor: float) -> WaterValue:
        slopes = tuple((part, factor * slope) for part, slope in self.slopes)
        return WaterValue(slopes, factor * self.constant)

    __rmul__ = __mul__

    def __sub__(self, other: WaterValue | float) -> WaterValue:
        return self + -1.0 * other


class Storage(_Stored):
    """Water in a reservoir, m³."""

    def __init__(self, parts: tuple[Part, ...]) -> None:
        super().__init__(Subject("storage", parts), Limit)

    def _worth(self) -> WaterValue:
        return WaterValue(((self._subject.parts[0], 1.0),))

    def __mul__(self, price: float) -> WaterValue:
        return self._worth() * price

    __rmul__ = __mul__

    def __sub__(self, reference: float) -> WaterValue:
        """Storage above a reference, to be multiplied by a price."""
        return self._worth() - reference


class Transit:
    """Water on its way through a river, m³. It has a value but no limits."""

    def __init__(self, part: Part) -> None:
        self._part = part

    def __mul__(self, price: float) -> WaterValue:
        return WaterValue(((self._part, price),))

    __rmul__ = __mul__

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Transit) and self._part == other._part

    def __hash__(self) -> int:
        return hash(self._part)

    def __repr__(self) -> str:
        return f"{self._part.name}.storage"


class WaterLevel:
    """A water level, m. The difference between two levels is a head."""

    def __init__(self, part: Part) -> None:
        self._part = part

    def __sub__(self, other: WaterLevel) -> Head:
        return Head((self._part, other._part))

    def __repr__(self) -> str:
        return f"{self._part.name}.level"


class Level(_Stored, WaterLevel):
    """Level of a reservoir, m."""

    def __init__(self, part: Part) -> None:
        Observation.__init__(self, Subject("level", (part,)), Limit)
        WaterLevel.__init__(self, part)

    def range(self, *, every: Duration) -> AtMost[Limit]:
        """Greatest less least level in each calendar period."""
        return AtMost(Observation(self._seen("range", Every(every, "clip")), Limit), both=False)


class Head(Observation[HeadLimit]):
    """Level of one water body above another, m, before losses."""

    def __init__(self, parts: tuple[Part, Part]) -> None:
        super().__init__(Subject("head", parts), HeadLimit)


class Opening(Observation[Limit]):
    """Opening of a gate: 0 is shut and 1 fully open."""

    def __init__(self, part: Part) -> None:
        super().__init__(Subject("opening", (part,)), Limit)


class OpenGates(Observation[Limit]):
    """Number of open gates. Add the `is_open` of several tunnels."""

    def __init__(self, parts: tuple[Part, ...]) -> None:
        super().__init__(Subject("open_gates", parts), Limit)

    def __add__(self, other: OpenGates) -> OpenGates:
        return OpenGates(self._subject.parts + other._subject.parts)


class Running(Observation[Limit]):
    """1 while a unit, plant or river runs and 0 while it is stopped."""

    def __init__(self, part: Part) -> None:
        super().__init__(Subject("running", (part,)), Limit)


@dataclass(frozen=True)
class Starting:
    """The moments when a unit starts, as a condition."""

    part: Part

    def __repr__(self) -> str:
        return f"{self.part.name}.starting"


type Quantity = Flow | Power | Storage | Opening | Running
"""What a state can give. The level of a reservoir follows from its storage."""


def sum[Q: (Flow, Power, OpenGates)](terms: Iterable[Q]) -> Q:
    """Sum of flows, powers or open gates. Unlike the built-in `sum`, it is never 0."""
    return functools.reduce(operator.add, terms)


@dataclass(frozen=True)
class LeastValue:
    """The least of several values of stored water: concave, as in cut tables."""

    cuts: tuple[WaterValue, ...]

    def __add__(self, other: TerminalValue) -> TerminalSum:
        return TerminalSum((self,)) + other

    __radd__ = __add__


@dataclass(frozen=True)
class TerminalSum:
    """Sum of water values that concern different reservoirs."""

    terms: tuple[WaterValue | LeastValue, ...]

    def __add__(self, other: TerminalValue) -> TerminalSum:
        return TerminalSum(
            self.terms + (other.terms if isinstance(other, TerminalSum) else (other,))
        )

    __radd__ = __add__


type TerminalValue = WaterValue | LeastValue | TerminalSum
"""Income after the horizon from the water that is left."""


def minimum(*cuts: WaterValue) -> LeastValue:
    """The least of several water values, each an upper bound on future income."""
    return LeastValue(cuts)
