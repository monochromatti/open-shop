"""Quantities that a schedule decides: flow, power, storage, level and states.

A component has its quantities as attributes, such as `lake.storage`. The same
expression observes a quantity, limits it, reads it from a schedule and
prescribes it in a simulation.

Each class has the methods that the solver supports for that quantity. There is
no `mean` of a storage and no `rate` of an on/off state.
"""

from __future__ import annotations

import functools
import operator
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from numbers import Real
from typing import TYPE_CHECKING, Literal, cast, overload

from . import _native
from ._clock import Duration, Time
from ._errors import InputError
from ._limits import (
    ConditionalLimit,
    HeadLimit,
    Limit,
    OperatingLimit,
    PriceableLimit,
    ReserveLimit,
)
from .expected import Data, Expected, Inflow, is_data
from .hydraulics import By

if TYPE_CHECKING:
    from .components import Turbine

type Kind = Literal[
    "flow", "power", "storage", "level", "head", "opening", "open_gates", "running", "reserve"
]
type Measure = Literal["value", "rate", "change", "range"]
type Partial = Literal["error", "clip", "drop"]
"""What to do with a period that reaches outside the known time."""


@dataclass(frozen=True)
class Part:
    """One object that carries, stores or switches something."""

    group: Literal[
        "unit", "plant", "tunnel", "river", "reservoir", "boundary", "junction", "reserve"
    ]
    name: str
    arriving: bool = False
    direction: Literal["up", "down"] | None = None
    """Of a reserve."""
    member: str | None = None
    """The unit whose part of a reserve this is."""


type Observable = tuple[Kind, Part]
"""One quantity of one object."""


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
        """Equal for equal subjects. Known data is told by identity."""
        return (self, tuple(id(data) for data in self.added))

    @property
    def itself(self) -> bool:
        """Whether this is the quantity at any time, and not a measure or window of it."""
        return self.measure == "value" and isinstance(self.window, (Always, type(None)))

    def __repr__(self) -> str:
        if self.kind == "head":
            text = " - ".join(f"{p.name}.level" for p in self.parts)
        elif self.kind == "reserve":
            owner = self.parts[0]
            text = f"{owner.name}.{owner.direction}"
            text += f".on({owner.member})" if owner.member is not None else ""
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
        if is_data(other):
            return self._limit(self._subject, other, other)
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
        return replace(self._observation <= bound, both=self._both)

    def __repr__(self) -> str:
        return f"{self._observation!r}.abs()" if self._both else repr(self._observation)


class Change[L: Limit](Observation[L]):
    """A change, positive when the quantity increases."""

    def abs(self) -> AtMost[L]:
        """The size of the change, up or down."""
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
        """The mean in each calendar period, any window of a length, or one period.

        If a bound changes within a window, its own mean counts.
        """
        return self._windowed(_window(every, rolling, between, partial), amount=False)

    def _windowed(
        self, window: Window, *, amount: bool
    ) -> Observation[PriceableLimit] | Observation[Limit]:
        subject = self._seen("value", window, amount=amount)
        if isinstance(window, Rolling):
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
        """The amount in each window: m³ of water or MWh of energy.

        A bound has one value for each whole period. With `partial="clip"`, a period that
        is half known has half the bound.
        """
        return self._windowed(_window(every, rolling, between, partial), amount=True)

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

    def __add__(self, other: Flow | float | Expected) -> Flow:
        mine = self._subject
        if isinstance(other, Flow):
            return Flow(mine.parts + other._subject.parts, mine.added + other._subject.added)
        if isinstance(other, (Real, Expected)):
            return Flow(mine.parts, (*mine.added, other))
        return NotImplemented

    __radd__ = __add__

    def costs(self, price: Data) -> OperatingLimit:
        """Charge a price for each m³ that passes."""
        return (self <= 0.0).or_pay(price)


class Power(_Carried):
    """Power in MW. The power of pumps counts as positive, also in a sum with turbines."""

    def __init__(self, parts: tuple[Part, ...]) -> None:
        super().__init__(Subject("power", parts), OperatingLimit)

    def __add__(self, other: Power) -> Power:
        if not isinstance(other, Power):
            return NotImplemented
        return Power(self._subject.parts + other._subject.parts)

    if not TYPE_CHECKING:

        def __sub__(self, other: object) -> Power:
            raise TypeError(
                "limits take sums of power, not differences: limit generation and pumping "
                "apart, and subtract the numbers of a schedule"
            )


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
    inflow: tuple[tuple[Part, float], ...] = ()
    """Income for each m³ of natural inflow in the last week."""

    def __add__(self, other: WaterValue | float) -> WaterValue:
        if isinstance(other, (int, float)):
            return WaterValue(self.slopes, self.constant + other, self.inflow)
        if not isinstance(other, WaterValue):
            return NotImplemented
        return WaterValue(
            _added(self.slopes, other.slopes),
            self.constant + other.constant,
            _added(self.inflow, other.inflow),
        )

    __radd__ = __add__

    def __mul__(self, factor: float) -> WaterValue:
        slopes, inflow = (
            tuple((part, factor * slope) for part, slope in terms)
            for terms in (self.slopes, self.inflow)
        )
        return WaterValue(slopes, factor * self.constant, inflow)

    __rmul__ = __mul__

    def __sub__(self, other: WaterValue | float) -> WaterValue:
        return self + -1.0 * other


type _Terms = tuple[tuple[Part, float], ...]


def _added(a: _Terms, b: _Terms) -> _Terms:
    slopes = dict(a)
    for part, slope in b:
        slopes[part] = slopes.get(part, 0.0) + slope
    return tuple(slopes.items())


def last_week(inflow: Inflow) -> WaterValue:
    """Natural inflow in the last 168 hours of the horizon, m³, to be multiplied by a price.

    It tells how a wet or dry end of the horizon changes a cut. A shorter horizon
    counts as a week with the same mean inflow.
    """
    return WaterValue((), 0.0, ((Part(*inflow._owner), 1.0),))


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
        """Greatest less least level in each calendar period.

        What is known of the level before the start counts in the period that has begun.
        If the bound changes within a period, its value at the beginning counts.
        """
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


class Reserved(Observation[ReserveLimit]):
    """Power that units hold back as a reserve, MW."""

    def __init__(self, part: Part) -> None:
        super().__init__(Subject("reserve", (part,)), ReserveLimit)

    @property
    def price(self) -> Expected:
        """Income from each MW that is held, per hour. It is 0 unless expected."""
        return Expected(f"{self!r}.price", 0.0)

    def on(self, unit: Turbine) -> Allocation:
        """The part of one unit."""
        return Allocation(Subject("reserve", (replace(self._subject.parts[0], member=unit.name),)))


@dataclass(frozen=True)
class Allocation:
    """The part of one unit in a reserve, MW. It can be read and prescribed, not limited."""

    _subject: Subject

    def __repr__(self) -> str:
        return repr(self._subject)


type Quantity = Flow | Power | Storage | Opening | Running
"""What can be observed. The level of a reservoir gives its storage."""


def sum[Q: (Flow, Power, OpenGates, WaterValue)](terms: Iterable[Q]) -> Q:
    """Sum of quantities of one kind. Unlike the built-in `sum`, it is never 0."""
    return functools.reduce(operator.add, terms)


type Transits = Mapping[Transit, Storage]


@dataclass(frozen=True)
class _JointValue:
    """A value that several reservoirs share."""

    def __add__(self, other: TerminalValue) -> TerminalSum:
        return TerminalSum((cast(JointValue, self),)) + other

    __radd__ = __add__


@dataclass(frozen=True)
class LeastValue(_JointValue):
    """The least of several values of stored water: concave, as in cut tables."""

    cuts: tuple[WaterValue, ...]
    transit: tuple[tuple[Transit, Storage], ...] = ()


@dataclass(frozen=True)
class PricedValue(_JointValue):
    """Values of stored water at several prices of electricity."""

    levels: tuple[tuple[float, LeastValue], ...]
    transit: tuple[tuple[Transit, Storage], ...] = ()


type JointValue = LeastValue | PricedValue


@dataclass(frozen=True)
class TerminalSum:
    """Sum of water values that concern different reservoirs."""

    terms: tuple[WaterValue | JointValue, ...]

    def __add__(self, other: TerminalValue) -> TerminalSum:
        return TerminalSum(
            self.terms + (other.terms if isinstance(other, TerminalSum) else (other,))
        )

    __radd__ = __add__


type TerminalValue = WaterValue | LeastValue | PricedValue | TerminalSum
"""Income after the horizon from the water that is left."""


def minimum(*cuts: WaterValue, transit: Transits | None = None) -> LeastValue:
    """The least of several water values, each an upper bound on future income.

    Args:
        transit: `{river.storage: lake.storage}` values water on its way like water in
            the reservoir that it will reach.
    """
    return LeastValue(cuts, tuple((transit or {}).items()))


type Volumes = tuple[float, ...]
"""The volume of each of several reservoirs, m³."""


@dataclass(frozen=True)
class SampledIncome[V]:
    """Cuts through samples of the income to go."""

    value: LeastValue
    """To be expected as `future_income`."""
    excess: Mapping[V, float]
    """How far each sample lies below the cuts, by volume. A large excess means that the
    income is not concave there, and that cuts cannot represent it."""


@overload
def cuts_from_incomes(
    storage: Storage, incomes: Mapping[float, float], *, transit: Transits | None = None
) -> SampledIncome[float]: ...
@overload
def cuts_from_incomes[V: Volumes](
    storage: Sequence[Storage], incomes: Mapping[V, float], *, transit: Transits | None = None
) -> SampledIncome[V]: ...
def cuts_from_incomes[V: Volumes](
    storage: Storage | Sequence[Storage],
    incomes: Mapping[float, float] | Mapping[V, float],
    *,
    transit: Transits | None = None,
) -> SampledIncome[float] | SampledIncome[V]:
    """The least concave function of the storage that is nowhere below the sampled incomes.

    ```python
    # The income to go tomorrow from each volume, averaged over what tomorrow may bring.
    tonight = op.cuts_from_incomes(pond.storage, {0.0: 9_000, 4e5: 21_000, 8e5: 24_000})
    case.expect({valley.future_income: tonight.value})
    ```

    For several reservoirs, give their storages as a tuple, and tuples of volumes. The
    cuts continue linearly beyond the samples, so sample the whole range that can be
    reached. A volume without a feasible schedule must not be left out.

    Args:
        incomes: Such as averages of `schedule.income.to_go`, by volume in m³.
        transit: As in `minimum`. The volumes must then include the water on its way.
    """
    if isinstance(storage, Storage):
        alone = cast(Mapping[float, float], incomes)
        found = _sampled((storage,), {(v,): income for v, income in alone.items()}, transit)
        return SampledIncome(found.value, {v: excess for (v,), excess in found.excess.items()})
    return _sampled(tuple(storage), cast(Mapping[V, float], incomes), transit)


def _sampled[V: Volumes](
    storages: Sequence[Storage], incomes: Mapping[V, float], transit: Transits | None
) -> SampledIncome[V]:
    volumes = sorted(incomes)
    found = samples_of(storages, volumes, transit).value([incomes[v] for v in volumes])
    return from_native(found, storages, volumes, transit)


def samples_of(
    storages: Sequence[Storage], volumes: Sequence[Volumes], transit: Transits | None
) -> _native.StorageSamples:
    if not all(isinstance(s, Storage) for s in storages):
        raise InputError("sample the storage of reservoirs, such as pond.storage")
    for river, lake in (transit or {}).items():
        if not isinstance(river, Transit) or not isinstance(lake, Storage):
            raise InputError("transit: write {river.storage: pond.storage}")
    towards = {river._part.name: _name(lake) for river, lake in (transit or {}).items()}
    return _native.StorageSamples([*map(_name, storages)], [[*v] for v in volumes], towards)


def _name(storage: Storage) -> str:
    return storage._subject.parts[0].name


def from_native[V: Volumes](
    found: _native.Cuts,
    storages: Sequence[Storage],
    volumes: Sequence[V],
    transit: Transits | None,
) -> SampledIncome[V]:
    cuts, excess = found
    planes = (
        sum(slope * (s - volume) for s, (volume, slope) in zip(storages, at, strict=True)) + income
        for income, at in cuts
    )
    value = minimum(*planes, transit=transit)
    return SampledIncome(value, dict(zip(volumes, excess, strict=True)))


def by_price(
    levels: By[WaterValue] | By[LeastValue] | By[WaterValue | LeastValue],
    *,
    transit: Transits | None = None,
) -> PricedValue:
    """A water value that depends on the price of electricity.

    The mean price of the last week, or of a shorter horizon, selects the two nearest
    levels, and the income is interpolated between them. Beyond the levels the nearest holds.

    ```python
    by_price({20.0: minimum(cut_1, cut_2), 60.0: minimum(cut_3, cut_4)})
    ```

    Args:
        levels: Water values by price, currency/MWh.
        transit: As in `minimum`.
    """
    if any(isinstance(value, LeastValue) and value.transit for value in levels.values()):
        raise InputError("give transit= to by_price, and not to its levels")
    found = {
        price: value if isinstance(value, LeastValue) else LeastValue((value,))
        for price, value in sorted(levels.items())
    }
    return PricedValue(tuple(found.items()), tuple((transit or {}).items()))
