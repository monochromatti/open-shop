"""Limits on quantities, and what it costs to exceed them.

The class of a limit says what can be done with it. A limit that the solver
cannot price has no `or_pay`, and one that it cannot make conditional has no
`when`, so a type checker rejects a model that the solver would refuse.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, ClassVar, Self

from ._clock import Duration
from .expected import Data, brief

if TYPE_CHECKING:
    from .components import Machine, Plant, Tunnel
    from .quantities import Running, Starting, Subject


@dataclass(frozen=True, eq=False, repr=False)
class Limit:
    """Bounds on an observed quantity. State one by comparing it with known data."""

    subject: Subject
    lower: Data | None
    upper: Data | None
    label: str | None = None
    condition: Running | Starting | None = None
    price: Data | None = None
    allowance: float | None = None

    @property
    def name(self) -> str:
        return self.label or repr(self)

    def named(self, name: str) -> Self:
        """Choose the name that reports and errors use."""
        return replace(self, label=name)

    def __repr__(self) -> str:
        what = repr(self.subject)
        if self.lower is not None and self.upper is self.lower:
            limit = f"{what} == {brief(self.lower)}"
        elif self.lower is not None and self.upper is not None:
            limit = f"{what} in [{brief(self.lower)}, {brief(self.upper)}]"
        elif self.lower is not None:
            limit = f"{what} >= {brief(self.lower)}"
        elif self.upper is not None:
            limit = f"{what} <= {brief(self.upper)}"
        else:
            limit = what
        if self.condition is not None:
            limit = f"{limit} when {self.condition!r}"
        return f"{limit} or pay {brief(self.price)}" if self.price is not None else limit

    if TYPE_CHECKING:
        # `a <= x <= b` and `if x <= b` need a truth value, which no limit has.
        __bool__: ClassVar[None]
    else:

        def __bool__(self) -> bool:
            raise TypeError(
                "a limit is neither true nor false; for two bounds write quantity.between(a, b)"
            )


class PriceableLimit(Limit):
    """A limit that may be exceeded at a price."""

    def or_pay(self, price: Data, *, up_to: float | None = None) -> Self:
        """Charge a price for what lies outside the limit.

        The price is per m³ of flow, MWh of power, m³ of storage or m of level,
        and for a change per unit of the quantity. `up_to` is the greatest
        deviation, in the unit of the bound.
        """
        return replace(self, price=price, allowance=up_to)


class ConditionalLimit(Limit):
    """A limit that may depend on whether a machine runs."""

    def when(self, condition: Running) -> Self:
        """Apply the limit only while a unit or plant runs."""
        return replace(self, condition=condition)


class OperatingLimit(PriceableLimit, ConditionalLimit):
    """A limit in each operating interval. It can have a price and a condition."""


class HeadLimit(Limit):
    """A limit on the difference between two water levels."""

    def when(self, condition: Running | Starting) -> Self:
        """Apply the limit only while a machine runs, or when a unit starts."""
        return replace(self, condition=condition)


class ReserveLimit(Limit):
    """An obligation to hold reserves, or the most that can be offered."""

    def or_pay(self, price: float) -> Self:
        """Charge a price for each MW that is missing, per hour.

        An obligation up and one down in the same reserve have the same price.
        """
        return replace(self, price=price)


@dataclass(frozen=True, eq=False)
class AtMostOne:
    """At most one of several groups of units runs at any time."""

    groups: tuple[tuple[Machine, ...], ...]
    label: str | None = None

    def named(self, name: str) -> Self:
        return replace(self, label=name)


@dataclass(frozen=True, eq=False)
class WaitAfterClosing:
    """Plants stand still for some time after any of the gates closes."""

    gates: tuple[Tunnel, ...]
    plants: tuple[Plant, ...]
    wait: Duration
    label: str | None = None

    def named(self, name: str) -> Self:
        return replace(self, label=name)


type Rule = Limit | AtMostOne | WaitAfterClosing
"""Anything that restricts operation."""


def at_most_one(*groups: Machine | Sequence[Machine]) -> AtMostOne:
    """At most one group runs at a time. Units in one group may run together."""
    return AtMostOne(tuple(tuple(g) if isinstance(g, Sequence) else (g,) for g in groups))


def wait_after_closing(
    gates: Sequence[Tunnel], *, plants: Sequence[Plant], wait: Duration
) -> WaitAfterClosing:
    """Keep plants stopped for `wait` after any of the gates closes."""
    return WaitAfterClosing(tuple(gates), tuple(plants), wait)
