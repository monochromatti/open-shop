"""The parts of a watercourse.

An argument such as `storage=(1e6, 4e6)` gives the range of a quantity, and the
attribute of the same name, `lake.storage`, is the quantity itself. Components
refer to each other directly, so a watercourse finds all of them from a few.
They hold no forecast and no state: values that change with each run, such as
`lake.inflow`, are given to `Watercourse.solve`. The body of a `Watercourse` names what
is assigned in it. Elsewhere, pass `name=`.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence

from ._clock import Duration, hours
from ._json import Json
from ._limits import Limit
from ._names import Named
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
from .inputs import Data, Inflow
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
        """Natural inflow, m³/s, which every forecast gives."""
        return Inflow(self.name, "reservoir")

    @property
    def storage(self) -> Storage:
        return Storage((Part("reservoir", self.name),))

    @property
    def level(self) -> Level:
        return Level(Part("reservoir", self.name))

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


class Boundary(Named):
    """The sea, or other water whose level is known."""

    def __init__(self, *, level: Data, name: str | None = None) -> None:
        """
        Args:
            level: Water level, m.
        """
        super().__init__(name)
        self._level = level

    @property
    def level(self) -> WaterLevel:
        return WaterLevel(Part("boundary", self.name))

    def _json(self, resolve: Resolve) -> dict[str, Json]:
        return {"name": self.name, "head": resolve(self._level)}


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

    def __init__(
        self,
        name: str | None,
        start_cost: Data,
        stop_cost: Data,
        minimum_up: Duration,
        minimum_down: Duration,
    ) -> None:
        super().__init__(name)
        self._start_cost = start_cost
        self._stop_cost = stop_cost
        self._minimum_up = minimum_up
        self._minimum_down = minimum_down

    def _switching(self, resolve: Resolve) -> Json:
        return {
            "minimum_up_time": hours(self._minimum_up),
            "minimum_down_time": hours(self._minimum_down),
            "startup_cost": resolve(self._start_cost),
            "shutdown_cost": resolve(self._stop_cost),
        }


class River(_Switched):
    """A river reach, in which water takes time to travel."""

    def __init__(
        self,
        source: Reservoir | RiverJunction,
        target: Reservoir | Boundary | RiverJunction,
        *,
        capacity: float,
        delay: Delay = "0h",
        share: float = 1.0,
        minimum_flow: float = 0.0,
        start_cost: Data = 0.0,
        stop_cost: Data = 0.0,
        minimum_up: Duration = "0h",
        minimum_down: Duration = "0h",
        name: str | None = None,
    ) -> None:
        """
        Args:
            capacity: Greatest flow, m³/s.
            delay: Travel time.
            share: Part of the water at a river junction that takes this way.
            minimum_flow: If positive, the river carries at least this flow or is dry.
            start_cost: Cost each time a dry river starts to run.
            stop_cost: Cost each time it runs dry.
            minimum_up: Least time from a start to the next stop.
            minimum_down: Least time from a stop to the next start.
        """
        super().__init__(name, start_cost, stop_cost, minimum_up, minimum_down)
        self.source = source
        self.target = target
        self._capacity = capacity
        self._delay = delay
        self._share = share
        self._minimum_flow = minimum_flow

    @property
    def inflow(self) -> Inflow:
        """Natural inflow at the upper end, m³/s. Without a value in the forecast it is 0."""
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
    """A tunnel, channel, gate, weir or spillway between two water levels."""

    def __init__(
        self,
        source: Node,
        target: Node | River,
        *,
        capacity: float,
        passage: Passage = (),
        gate: Gate | None = None,
        into: River | None = None,
        name: str | None = None,
    ) -> None:
        """
        Args:
            target: The water level at the lower end. Into a river, water falls freely.
            capacity: Greatest flow in either direction, m³/s.
            passage: What the water passes from source to target. Nothing equates the heads.
            gate: Openings that can be chosen. Without a gate the tunnel is open.
            into: The river that the water enters, if `target` only states the level.
        """
        super().__init__(name)
        self.source = source
        self.target = target
        self.into = into
        self._capacity = capacity
        self._passage = passage
        self._gate = gate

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
            "discharge_river": self.into.name if self.into else None,
            "capacity": self._capacity,
            "passage": passage(self._passage),
            **({"gate": self._gate._json()} if self._gate else {}),
        }


class _Machine(_Switched):
    """A turbine or pump."""

    _flow: Range
    _power: Range
    _head: Range
    _electrical: float | Curve
    _penstock_loss: float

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

    def __init__(
        self,
        *,
        flow: Range,
        power: Range,
        head: Range,
        efficiency: float | Quadratic | Hill,
        generator: float | Curve = 1.0,
        penstock_loss: float = 0.0,
        minimum_efficiency: float = 0.0,
        reserve_available: Data = 1.0,
        reserve_energy: tuple[float, float] | None = None,
        start_cost: Data = 0.0,
        stop_cost: Data = 0.0,
        minimum_up: Duration = "0h",
        minimum_down: Duration = "0h",
        name: str | None = None,
    ) -> None:
        """
        Args:
            flow: Least and greatest discharge while running, m³/s.
            power: Least and greatest generation while running, MW.
            head: Least and greatest net head, m.
            efficiency: Hydraulic efficiency: a constant, a parabola or measured curves.
            generator: Electrical efficiency: a constant, or by power in MW.
            penstock_loss: Factor R of the head loss R·Q², s²/m⁵.
            minimum_efficiency: Least hydraulic efficiency while running.
            reserve_available: 1 while the unit may hold reserves, otherwise 0.
            reserve_energy: Energy up and down that the unit can deliver to all reserves
                that last, MWh.
            start_cost: Cost of each start.
            stop_cost: Cost of each stop.
            minimum_up: Least time from a start to the next stop.
            minimum_down: Least time from a stop to the next start.
        """
        super().__init__(name, start_cost, stop_cost, minimum_up, minimum_down)
        self._flow = flow
        self._power = power
        self._head = head
        self._efficiency = efficiency
        self._electrical = generator
        self._penstock_loss = penstock_loss
        self._minimum_efficiency = minimum_efficiency
        self._reserve_available = reserve_available
        self._reserve_energy = reserve_energy

    def _json(self, plant: str, resolve: Resolve) -> dict[str, Json]:
        up, down = self._reserve_energy or (None, None)
        available = resolve(self._reserve_available)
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
        motor: float | Curve = 1.0,
        penstock_loss: float = 0.0,
        start_cost: Data = 0.0,
        stop_cost: Data = 0.0,
        minimum_up: Duration = "0h",
        minimum_down: Duration = "0h",
        name: str | None = None,
    ) -> None:
        """
        Args:
            flow: Least and greatest discharge while running, m³/s.
            power: Least and greatest consumption while running, MW.
            head: Least and greatest lift, m.
            efficiency: Hydraulic efficiency. A `PumpCurve` makes the speed fixed.
            motor: Electrical efficiency: a constant, or by power in MW.
            penstock_loss: Factor R of the head loss R·Q², s²/m⁵.
            start_cost: Cost of each start.
            stop_cost: Cost of each stop.
            minimum_up: Least time from a start to the next stop.
            minimum_down: Least time from a stop to the next start.
        """
        super().__init__(name, start_cost, stop_cost, minimum_up, minimum_down)
        self._flow = flow
        self._power = power
        self._head = head
        self._efficiency = efficiency
        self._electrical = motor
        self._penstock_loss = penstock_loss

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

    def __init__(
        self,
        source: Node,
        target: Node,
        units: Sequence[Turbine] | Sequence[Pump],
        *,
        outlet: Passage | None = None,
        into: River | None = None,
        start_cost: Data = 0.0,
        stop_cost: Data = 0.0,
        minimum_up: Duration = "0h",
        minimum_down: Duration = "0h",
        name: str | None = None,
    ) -> None:
        """
        Args:
            target: The water that states the level at the outlet.
            units: Either turbines or pumps.
            outlet: What the water of all units passes on its way to the target.
            into: The river that the water enters, if `target` only states the level.
            start_cost: Cost of each start of the first unit.
            stop_cost: Cost of each stop of the last unit.
            minimum_up: Least time from a start to the next stop.
            minimum_down: Least time from a stop to the next start.
        """
        super().__init__(name, start_cost, stop_cost, minimum_up, minimum_down)
        self.source = source
        self.target = target
        self.units: tuple[Machine, ...] = tuple(units)
        self.into = into
        self._outlet = outlet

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
            "discharge_river": self.into.name if self.into else None,
            **({"outlet": passage(self._outlet)} if self._outlet is not None else {}),
            "switching": self._switching(resolve),
        }


class Reserve(Named):
    """Power that running turbines keep ready, up or down, for a reserve market or an obligation.

    `up` and `down` are the MW that all its units hold. Limit them to state an
    obligation or the most that can be sold:

    ```python
    fcr = Reserve([g1, g2], response="30s", up_price=fcr_price)
    obligation = (fcr.up >= 5).or_pay(300)
    offer = fcr.up <= 12
    ```
    """

    def __init__(
        self,
        units: Sequence[Turbine],
        *,
        response: Duration,
        activation: Duration = "0h",
        up_price: Data = 0.0,
        down_price: Data = 0.0,
        name: str | None = None,
    ) -> None:
        """
        Args:
            units: Turbines that may take part.
            response: Time to reach the reserved power.
            activation: How long the units must be able to deliver it. If positive, each
                turbine needs a `reserve_energy`.
            up_price: Income from power held for an increase, currency/MW per hour.
            down_price: The same for a decrease.
        """
        super().__init__(name)
        self.units = tuple(units)
        self._response = response
        self._activation = activation
        self._up_price = up_price
        self._down_price = down_price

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
            "up_price": resolve(self._up_price),
            "down_price": resolve(self._down_price),
        }


type Component = Reservoir | Boundary | Junction | RiverJunction | River | Tunnel | Plant | Reserve
