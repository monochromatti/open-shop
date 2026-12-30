"""The parts of a watercourse.

What a component must have is an argument, and every other setting is a method
that returns a changed copy:

```python
g1 = Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9).start_cost(100)
```

An argument such as `storage=(1e6, 4e6)` gives the range of a quantity, and the
attribute of the same name, `lake.storage`, is the quantity itself. Components
refer to each other directly, so a watercourse finds all of them from a few.
They hold nothing that changes with each run: a case observes `lake.level` and
expects `lake.inflow`. The body of a `Watercourse` names what is assigned in it.
Elsewhere, pass `name=`.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from itertools import pairwise
from typing import Self

from ._clock import Duration, hours
from ._errors import InputError
from ._json import Json
from ._limits import Limit
from ._names import Named
from .expected import Data, Dated, Expected, Inflow, Worth
from .hydraulics import (
    Curve,
    Delay,
    Gate,
    Hill,
    Passage,
    Polynomial,
    PumpCurve,
    Quadratic,
    curve,
    passage,
    transport,
)
from .quantities import (
    Flow,
    Level,
    Observation,
    OpenGates,
    Opening,
    Part,
    Power,
    Reserved,
    Running,
    Starting,
    Storage,
    Subject,
    Transit,
    WaterLevel,
)

type Range = tuple[float, float]
type Resolve = Callable[[Data], Json]
"""Turns known data into the values over time that the core reads."""


def _bounds(limits: Range) -> Json:
    return {"min": limits[0], "max": limits[1]}


class Reservoir(Named):
    """A lake or pond."""

    def __init__(
        self, *, storage: Range, level: Curve | Polynomial, name: str | None = None
    ) -> None:
        """
        Args:
            storage: Least and greatest storage, m³.
            level: Water level in m by storage in m³.
        """
        super().__init__(name)
        self._storage = storage
        self._level = level

    @property
    def inflow(self) -> Inflow:
        """Natural inflow, m³/s, which every case expects."""
        return Inflow(self.name, "reservoir")

    @property
    def storage(self) -> Storage:
        """Water in the reservoir, m³."""
        return Storage((Part("reservoir", self.name),))

    @property
    def level(self) -> Level:
        """Water level, m."""
        return Level(Part("reservoir", self.name))

    @property
    def water_value(self) -> Worth:
        """What a m³ is worth at the end of a case, currency."""
        return Worth("reservoir", self.name)

    def _storage_at(self, level: float) -> float:
        """The storage at an observed level, by halving: the level rises with storage."""
        low, high = self._storage
        if not self._level_at(low) - 1e-9 <= level <= self._level_at(high) + 1e-9:
            raise InputError(
                f"{self.name}.level: {level:g} m lies outside "
                f"{self._level_at(low):g} to {self._level_at(high):g} m"
            )
        for _ in range(60):
            middle = (low + high) / 2
            if self._level_at(middle) < level:
                low = middle
            else:
                high = middle
        return (low + high) / 2

    def _level_at(self, storage: float) -> float:
        if isinstance(self._level, Polynomial):
            p, v = self._level, storage - self._level.reference_volume
            return p.elevation + p.slope * v + p.curvature * v * v
        points = sorted(self._level.items())
        for (a, x), (b, y) in pairwise(points):
            if storage <= b:
                return x + (y - x) * (storage - a) / (b - a)
        return points[-1][1]

    def _json(self, resolve: Resolve) -> dict[str, Json]:
        return {
            "name": self.name,
            "storage": _bounds(self._storage),
            "level": (
                self._level._json()
                if isinstance(self._level, Polynomial)
                else {"kind": "table", **curve(self._level)}
            ),
            "inflow": resolve(self.inflow),
        }


class OutsideLevel(Expected, WaterLevel):
    """A water level that is known beforehand, m."""

    def __init__(self, part: Part, usual: Dated) -> None:
        WaterLevel.__init__(self, part)
        Expected.__init__(self, f"{part.name}.level", usual)


class Boundary(Named):
    """The sea, or other water whose level is known."""

    def __init__(self, *, level: Dated, name: str | None = None) -> None:
        """
        Args:
            level: Water level, m, unless a case expects another one, such as a tide.
        """
        super().__init__(name)
        self._level = level

    @property
    def level(self) -> OutsideLevel:
        """Water level, m. It is the one given here unless a case expects another."""
        return OutsideLevel(Part("boundary", self.name), self._level)

    def _json(self, resolve: Resolve) -> dict[str, Json]:
        return {"name": self.name, "head": resolve(self.level)}


class Junction(Named):
    """A point where tunnels and plants meet under pressure, without storing water."""

    def __init__(self, *, name: str | None = None) -> None:
        super().__init__(name)

    @property
    def level(self) -> Observation[Limit]:
        """Pressure head, m. A limit holds at every moment."""
        return Observation(Subject("level", (Part("junction", self.name),)), Limit)


class RiverJunction(Named):
    """A point where rivers meet, part or begin below an outlet."""

    def __init__(self, *, name: str | None = None) -> None:
        super().__init__(name)


type Node = Reservoir | Junction | Boundary
"""Where a tunnel or plant can end: a point with a water level or pressure."""


class _Switched(Named):
    """Something that is started and stopped."""

    _start_cost: Dated = 0.0
    _stop_cost: Dated = 0.0
    _minimum_up: Duration = "0h"
    _minimum_down: Duration = "0h"

    def start_cost(self, cost: Dated) -> Self:
        """Cost of each start. Of a plant, that is when the first unit starts."""
        return self._with(start_cost=cost)

    def stop_cost(self, cost: Dated) -> Self:
        """Cost of each stop. Of a plant, that is when the last unit stops."""
        return self._with(stop_cost=cost)

    def minimum_up(self, time: Duration) -> Self:
        """Least time from a start to the next stop."""
        return self._with(minimum_up=time)

    def minimum_down(self, time: Duration) -> Self:
        """Least time from a stop to the next start."""
        return self._with(minimum_down=time)

    def _switching(self, resolve: Resolve) -> Json:
        return {
            "minimum_up_time": hours(self._minimum_up),
            "minimum_down_time": hours(self._minimum_down),
            "startup_cost": resolve(self._start_cost),
            "shutdown_cost": resolve(self._stop_cost),
        }


class River(_Switched):
    """A river reach, in which water takes time to travel downstream.

    The level at its lower end does not affect the flow. A channel that can flow
    both ways is a `Tunnel` instead.
    """

    _delay: Delay = "0h"
    _share: float = 1.0
    _minimum_flow: float = 0.0

    def __init__(
        self,
        source: Reservoir | RiverJunction,
        target: Reservoir | Boundary | RiverJunction,
        *,
        capacity: float,
        name: str | None = None,
    ) -> None:
        """
        Args:
            capacity: Greatest flow, m³/s.
        """
        super().__init__(name)
        self.source = source
        self.target = target
        self._capacity = capacity

    def delay(self, time: Delay) -> Self:
        """Travel time. Without it, water arrives at once."""
        return self._with(delay=time)

    def share(self, share: float) -> Self:
        """Part of the water at a river junction that takes this way."""
        return self._with(share=share)

    def minimum_flow(self, flow: float) -> Self:
        """The river carries at least this flow, m³/s, or is dry."""
        return self._with(minimum_flow=flow)

    @property
    def inflow(self) -> Inflow:
        """Natural inflow at the upper end, m³/s. It is 0 unless a case expects it."""
        return Inflow(self.name, "river")

    @property
    def flow(self) -> Flow:
        """All water that enters the river, m³/s."""
        return Flow((Part("river", self.name),))

    @property
    def arrival(self) -> Flow:
        """Flow out of the lower end, m³/s."""
        return Flow((Part("river", self.name, arriving=True),))

    @property
    def running(self) -> Running:
        return Running(Part("river", self.name))

    @property
    def storage(self) -> Transit:
        """Water on its way, m³."""
        return Transit(Part("river", self.name))

    @property
    def water_value(self) -> Worth:
        """What a m³ on its way at the end of a case is worth. It is 0 unless expected."""
        return Worth("river", self.name)

    def _json(self, resolve: Resolve) -> dict[str, Json]:
        return {
            "name": self.name,
            "source": self.source.name,
            "target": self.target.name,
            "capacity": self._capacity,
            "transport": transport(self._delay),
            "inflow": resolve(self.inflow),
            "allocation": self._share,
            "minimum_flow": self._minimum_flow,
            "switching": self._switching(resolve),
        }


class Tunnel(Named):
    """A tunnel, channel, gate, weir or spillway between two water levels.

    The levels drive the flow, in either direction. Only a tunnel that leads into
    a river flows one way.
    """

    _passage: Passage = ()
    _gate: Gate | None = None
    _into: River | None = None

    def __init__(
        self,
        source: Node,
        target: Node | River,
        *,
        capacity: float,
        name: str | None = None,
    ) -> None:
        """
        Args:
            target: The water level at the lower end. Into a river, water falls freely.
            capacity: Greatest flow in either direction, m³/s.
        """
        super().__init__(name)
        self.source = source
        self.target = target
        self._capacity = capacity

    def passage(self, passage: Passage) -> Self:
        """What the water passes from source to target. Without it, the heads are equal."""
        return self._with(passage=passage)

    def gate(self, gate: Gate) -> Self:
        """Openings that can be chosen. Without a gate the tunnel is open."""
        return self._with(gate=gate)

    def into(self, river: River) -> Self:
        """The river that the water enters, if `target` only states the level."""
        return self._with(into=river)

    @property
    def flow(self) -> Flow:
        """Flow in m³/s, negative from target to source."""
        return Flow((Part("tunnel", self.name),))

    @property
    def opening(self) -> Opening:
        return Opening(Part("tunnel", self.name))

    @property
    def is_open(self) -> OpenGates:
        """1 while the gate is open, for counting open gates."""
        return OpenGates((Part("tunnel", self.name),))

    def _json(self, resolve: Resolve) -> dict[str, Json]:
        return {
            "name": self.name,
            "source": self.source.name,
            "target": self.target.name,
            "discharge_river": self._into.name if self._into else None,
            "capacity": self._capacity,
            "passage": passage(self._passage),
            **({"gate": self._gate._json()} if self._gate else {}),
        }


class _Machine(_Switched):
    """A turbine or pump."""

    _electrical: float | Curve = 1.0
    _penstock_loss: float = 0.0

    def __init__(self, name: str | None, flow: Range, power: Range, head: Range) -> None:
        super().__init__(name)
        self._flow = flow
        self._power = power
        self._head = head

    def penstock_loss(self, factor: float) -> Self:
        """Factor R of the head loss R·Q² in the unit's own penstock, s²/m⁵."""
        return self._with(penstock_loss=factor)

    @property
    def flow(self) -> Flow:
        """Discharge, m³/s."""
        return Flow((Part("unit", self.name),))

    @property
    def power(self) -> Power:
        """Generation, or consumption of a pump, MW."""
        return Power((Part("unit", self.name),))

    @property
    def running(self) -> Running:
        return Running(Part("unit", self.name))

    @property
    def starting(self) -> Starting:
        return Starting(Part("unit", self.name))

    def _common(self, plant: str, resolve: Resolve) -> dict[str, Json]:
        electrical = self._electrical
        return {
            "name": self.name,
            "plant": plant,
            "flow": _bounds(self._flow),
            "power": _bounds(self._power),
            "head": _bounds(self._head),
            "electrical_efficiency": (
                curve(electrical) if isinstance(electrical, Mapping) else electrical
            ),
            "loss_factor": self._penstock_loss,
            "switching": self._switching(resolve),
        }


def _efficiency(value: float | Quadratic | Hill) -> Json:
    return Quadratic(value)._json() if isinstance(value, (int, float)) else value._json()


class Turbine(_Machine):
    """A generating unit."""

    _minimum_efficiency: float = 0.0
    _reserve_energy: tuple[float, float] | None = None

    def __init__(
        self,
        *,
        flow: Range,
        power: Range,
        head: Range,
        efficiency: float | Quadratic | Hill,
        name: str | None = None,
    ) -> None:
        """
        Args:
            flow: Least and greatest discharge while running, m³/s.
            power: Least and greatest generation while running, MW.
            head: Least and greatest net head, m.
            efficiency: Hydraulic efficiency: a constant, a parabola or measured curves.
        """
        super().__init__(name, flow, power, head)
        self._efficiency = efficiency

    def generator(self, efficiency: float | Curve) -> Self:
        """Electrical efficiency: a constant, or by power in MW. Without it, 1."""
        return self._with(electrical=efficiency)

    def minimum_efficiency(self, efficiency: float) -> Self:
        """Least hydraulic efficiency while running."""
        return self._with(minimum_efficiency=efficiency)

    def reserve_energy(self, *, up: float, down: float) -> Self:
        """Energy that the unit can deliver to all reserves that last, MWh."""
        return self._with(reserve_energy=(up, down))

    @property
    def reserve_available(self) -> Expected:
        """1 while the unit may hold reserves and otherwise 0. It is 1 unless expected."""
        return Expected(f"{self.name}.reserve_available", 1.0)

    def _json(self, plant: str, resolve: Resolve) -> dict[str, Json]:
        up, down = self._reserve_energy or (None, None)
        available = resolve(self.reserve_available)
        return {
            **self._common(plant, resolve),
            "efficiency": _efficiency(self._efficiency),
            "minimum_efficiency": self._minimum_efficiency,
            "reserve": {"available": available, "up_energy": up, "down_energy": down},
        }


class Pump(_Machine):
    """A pumping unit. Its plant runs from the lower water to the upper."""

    def __init__(
        self,
        *,
        flow: Range,
        power: Range,
        head: Range,
        efficiency: float | Quadratic | Hill | PumpCurve,
        name: str | None = None,
    ) -> None:
        """
        Args:
            flow: Least and greatest discharge while running, m³/s.
            power: Least and greatest consumption while running, MW.
            head: Least and greatest lift, m.
            efficiency: Hydraulic efficiency. A `PumpCurve` makes the speed fixed.
        """
        super().__init__(name, flow, power, head)
        self._efficiency = efficiency

    def motor(self, efficiency: float | Curve) -> Self:
        """Electrical efficiency: a constant, or by power in MW. Without it, 1."""
        return self._with(electrical=efficiency)

    def _json(self, plant: str, resolve: Resolve) -> dict[str, Json]:
        fixed = isinstance(self._efficiency, PumpCurve)
        return {
            **self._common(plant, resolve),
            "mode": "pump",
            # The characteristic of a fixed-speed pump holds its efficiency.
            "efficiency": _efficiency(
                1.0 if isinstance(self._efficiency, PumpCurve) else self._efficiency
            ),
            **({"pump_characteristic": self._efficiency._json()} if fixed else {}),
        }


type Machine = Turbine | Pump


class Plant(_Switched):
    """Units with a common intake and outlet. It runs while any of them runs."""

    _outlet: Passage | None = None
    _into: River | None = None

    def __init__(
        self,
        source: Node,
        target: Node,
        units: Sequence[Turbine] | Sequence[Pump],
        *,
        name: str | None = None,
    ) -> None:
        """
        Args:
            target: The water that states the level at the outlet.
            units: Either turbines or pumps.
        """
        super().__init__(name)
        self.source = source
        self.target = target
        self.units: tuple[Machine, ...] = tuple(units)

    def outlet(self, passage: Passage) -> Self:
        """What the water of all units passes on its way to the target."""
        return self._with(outlet=passage)

    def into(self, river: River) -> Self:
        """The river that the water enters, if `target` only states the level."""
        return self._with(into=river)

    @property
    def flow(self) -> Flow:
        """Discharge of all units, m³/s."""
        return Flow((Part("plant", self.name),))

    @property
    def power(self) -> Power:
        """Generation or consumption of all units, MW."""
        return Power((Part("plant", self.name),))

    @property
    def running(self) -> Running:
        return Running(Part("plant", self.name))

    def _json(self, resolve: Resolve) -> dict[str, Json]:
        return {
            "name": self.name,
            "source": self.source.name,
            "target": self.target.name,
            "discharge_river": self._into.name if self._into else None,
            **({"outlet": passage(self._outlet)} if self._outlet is not None else {}),
            "switching": self._switching(resolve),
        }


class Reserve(Named):
    """Power that running turbines keep ready, up or down, for a reserve market or an obligation.

    `up` and `down` are the MW that all its units hold. A case expects their prices,
    and limits them to state an obligation or the most that can be sold:

    ```python
    fcr = Reserve([g1, g2], response="30s")
    case.expect({fcr.up.price: 12.0}).limit(
        owed=(fcr.up >= 5).or_pay(300),
        offered=fcr.up <= 12,
    )
    ```
    """

    _activation: Duration = "0h"

    def __init__(
        self, units: Sequence[Turbine], *, response: Duration, name: str | None = None
    ) -> None:
        """
        Args:
            units: Turbines that may take part.
            response: Time to reach the reserved power.
        """
        super().__init__(name)
        self.units = tuple(units)
        self._response = response

    def activation(self, time: Duration) -> Self:
        """How long the units must be able to deliver it. Each needs a `reserve_energy`."""
        return self._with(activation=time)

    @property
    def up(self) -> Reserved:
        """Power by which the units can increase, MW."""
        return Reserved(Part("reserve", self.name, direction="up"))

    @property
    def down(self) -> Reserved:
        """Power by which the units can decrease, MW."""
        return Reserved(Part("reserve", self.name, direction="down"))

    def _json(self, resolve: Resolve) -> dict[str, Json]:
        return {
            "name": self.name,
            "units": [unit.name for unit in self.units],
            "response_hours": hours(self._response),
            "activation_hours": hours(self._activation),
            "up_price": resolve(self.up.price),
            "down_price": resolve(self.down.price),
        }


type Component = Reservoir | Boundary | Junction | RiverJunction | River | Tunnel | Plant | Reserve
