"""A watercourse: what is built, from the uppermost lake to the sea."""

from __future__ import annotations

from collections.abc import Iterable, Mapping

from ._clock import Duration, Time
from ._core_case import Network
from ._errors import InputError
from ._limits import AtMostOne, Limit, WaitAfterClosing
from ._names import Named
from .case import Case
from .components import (
    Boundary,
    Component,
    Junction,
    Plant,
    Pump,
    Reserve,
    Reservoir,
    River,
    RiverJunction,
    Tunnel,
    Turbine,
)
from .expected import PRICE, Expected, FutureIncome

_COMPONENTS = (Reservoir, Boundary, Junction, RiverJunction, River, Tunnel, Plant, Reserve)
_LIMITS = (Limit, AtMostOne, WaitAfterClosing)


class Watercourse:
    """Reservoirs, plants and what connects them.

    Describe one as a class. Each component has the name of its attribute:

    ```python
    class Valley(Watercourse):
        lake = Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
        sea = Boundary(level=20.0)
        g1 = Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
        station = Plant(lake, sea, [g1])

    valley = Valley()
    ```

    Lists and tuples of components count as well. A watercourse that is built from a
    table takes its components as an argument, and then each needs a `name=`.
    """

    def __init_subclass__(cls) -> None:
        for name, value in vars(cls).items():
            if isinstance(value, _LIMITS):
                raise TypeError(f"{cls.__name__}.{name} is a limit: give it to a case, limit(...)")
            items = value if isinstance(value, (list, tuple)) else ()
            for i, item in enumerate(items):
                if isinstance(item, Named):
                    item.__set_name__(cls, f"{name}[{i}]")
            if isinstance(value, Named) and hasattr(Watercourse, name):
                raise TypeError(f"{cls.__name__}.{name} hides what every watercourse has")

    def __init__(self, components: Iterable[Component] = ()) -> None:
        """
        Args:
            components: Parts beside those of the class. What they refer to is included.
        """
        members = [*_members(type(self)), *components]
        self._network = Network.of(m for m in members if isinstance(m, _COMPONENTS))
        machines = [m for m in members if isinstance(m, (Turbine, Pump))]
        housed = {unit.name: unit for plant in self._network.plants for unit in plant.units}
        if idle := [m.name for m in machines if housed.get(m.name) is not m]:
            raise InputError(f"{', '.join(idle)}: a machine must belong to a plant")
        for reserve in self._network.reserves:
            for unit in reserve.units:
                if housed.get(unit.name) is not unit:
                    raise InputError(
                        f"{reserve.name}: {unit.name} is not the unit of that name in a plant; a "
                        "setting such as start_cost() makes a changed copy, so use it where the "
                        "unit is made"
                    )

    @property
    def price(self) -> Expected:
        """Price of electricity, currency/MWh."""
        return PRICE

    @property
    def future_income(self) -> FutureIncome:
        """Income after a case, currency, where it depends on several reservoirs together."""
        return FutureIncome()

    def parts[C: Component | Turbine | Pump](self, kind: type[C]) -> tuple[C, ...]:
        """All components of one kind, such as `parts(Turbine)`."""
        w = self._network
        units = [unit for plant in w.plants for unit in plant.units]
        found = (*w.reservoirs, *w.boundaries, *w.rivers, *w.tunnels, *w.plants, *w.reserves)
        return tuple(c for c in (*found, *units) if isinstance(c, kind))

    def case(self, start: Time, end: Time, *, every: Duration | Mapping[Time, Duration]) -> Case:
        """Some hours of operation, to be described and then solved.

        Args:
            every: Time between decisions, such as `"1h"`. It can change on the way:
                `{start: "15m", tomorrow: "1h"}`.
        """
        return Case._of(self._network, start, end, every)

    def __repr__(self) -> str:
        w = self._network
        objects = (*w.reservoirs, *w.rivers, *w.tunnels, *w.plants, *w.reserves)
        return f"{type(self).__name__}({', '.join(o.name for o in objects)})"


def _members(cls: type) -> list[Component | Turbine | Pump]:
    """Components of a class and those it extends. Later definitions replace earlier."""
    found: dict[str, object] = {}
    for base in reversed(cls.__mro__):
        if issubclass(base, Watercourse) and base is not Watercourse:
            found |= vars(base)
    values = [v for v in found.values() for v in (v if isinstance(v, (list, tuple)) else [v])]
    return [v for v in values if isinstance(v, (*_COMPONENTS, Turbine, Pump))]
