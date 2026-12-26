"""A watercourse: what it consists of, what restricts it, and how to schedule it."""

from __future__ import annotations

import copy
import json
from collections.abc import Iterable, Mapping, MutableMapping
from dataclasses import asdict, dataclass
from typing import Self

from . import _native
from ._case import Lowering, Network, inputs_of
from ._clock import Duration, seconds
from ._errors import InputError
from ._json import Json
from ._limits import AtMostOne, Limit, Rule, WaitAfterClosing
from ._names import Named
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
from .forecast import Forecast
from .inputs import Data, Input
from .quantities import (
    Allocation,
    Flow,
    Opening,
    Part,
    Quantity,
    Running,
    TerminalValue,
)
from .schedule import Schedule
from .state import Histories, Past, State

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


type Member = Component | Rule
"""What a watercourse consists of."""

_COMPONENTS = (Reservoir, Boundary, Junction, RiverJunction, River, Tunnel, Plant, Reserve)
_RULES = (Limit, AtMostOne, WaitAfterClosing)


class _Body(dict[str, object]):
    """The body of a class, which gives names to what is assigned in it."""

    def __setitem__(self, key: str, value: object) -> None:
        super().__setitem__(key, value if key.startswith("__") else _named(value, key))


def _named(value: object, name: str) -> object:
    if isinstance(value, Named):
        if value._name is None:
            value._name = name
    elif isinstance(value, _RULES):
        return value if value.label is not None else value.named(name)
    elif type(value) is list:
        return [_named(item, f"{name}[{i}]") for i, item in enumerate(value)]
    elif type(value) is tuple:
        return tuple(_named(item, f"{name}[{i}]") for i, item in enumerate(value))
    return value


class _Meta(type):
    @classmethod
    def __prepare__(
        metacls, name: str, bases: tuple[type, ...], /, **kwds: object
    ) -> MutableMapping[str, object]:
        return _Body()


class Watercourse(metaclass=_Meta):
    """Reservoirs, plants and what connects them, with their limits and what water is worth.

    Describe one as a class. Each component and limit has the name of its attribute:

    ```python
    class Valley(Watercourse):
        spot = Input()

        lake = Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
        sea = Boundary(level=20.0)
        g1 = Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
        station = Plant(lake, sea, [g1])

        price = spot
        terminal_value = 0.009 * lake.storage

        ramp = abs(station.power.rate()) <= 12
        firm = (station.power.mean(every="12h") >= 6).or_pay(80)

    valley = Valley()
    schedule = valley.solve(forecast, {valley.lake.storage: 3e6})
    ```

    A subclass is a study: it adds attributes, replaces them, or lifts a limit with
    `ramp = None`. Lists of components or limits count as well.

    A watercourse that is built from data takes the same parts as arguments, and then
    each component needs a `name=`.
    """

    price: Data | None = None
    """Price of electricity, currency/MWh."""
    terminal_value: TerminalValue | None = None
    """Income after the horizon from the water that is left."""

    def __init_subclass__(cls) -> None:
        for name, value in vars(cls).items():
            if isinstance(value, bool) and not name.startswith("_"):
                raise TypeError(
                    f"{cls.__name__}.{name} is {value}, not a limit: "
                    "comparing two quantities only says if they are equal"
                )
            if hasattr(Watercourse, name) and isinstance(value, (Named, *_RULES)):
                if name not in ("price", "terminal_value"):
                    raise TypeError(f"{cls.__name__}.{name} hides a method of Watercourse")

    def __init__(
        self,
        components: Iterable[Component] = (),
        *,
        price: Data | None = None,
        limits: Iterable[Rule] = (),
        terminal_value: TerminalValue | None = None,
    ) -> None:
        """
        Args:
            components: Parts beside those of the class. What they refer to is included.
            price: Price of electricity, currency/MWh, in place of that of the class.
            limits: Restrictions beside those of the class.
            terminal_value: Value of the water that is left, in place of that of the class.
        """
        if price is not None:
            self.price = price
        if terminal_value is not None:
            self.terminal_value = terminal_value
        members = [*_members(type(self)), *components]
        machines = [m for m in members if isinstance(m, (Turbine, Pump))]
        self._network = Network.of(m for m in members if isinstance(m, _COMPONENTS))
        housed = {id(unit) for plant in self._network.plants for unit in plant.units}
        if idle := [m.name for m in machines if id(m) not in housed]:
            raise InputError(f"{', '.join(idle)}: a machine must belong to a plant")
        self._rules = tuple(m for m in members if isinstance(m, _RULES))
        self._add(limits)

    def _add(self, limits: Iterable[Rule]) -> None:
        for rule in limits:
            if not isinstance(rule, _RULES):
                what = repr(rule) if len(repr(rule)) <= 60 else f"a {type(rule).__name__}"
                raise InputError(
                    f"{what} is not a limit: compare a quantity with known data, "
                    "not with another quantity"
                )
            self._rules += (rule,)

    def with_limits(self, *limits: Rule, **named: Rule) -> Self:
        """The same watercourse with more limits, such as `with_limits(outage=g1.running == 0)`."""
        other = copy.copy(self)
        other._add([*limits, *(rule.named(name) for name, rule in named.items())])
        return other

    @property
    def inputs(self) -> frozenset[Input]:
        """What a forecast can give. Only the inflow of a river may be left out."""
        return inputs_of(self._network, self.price, self._rules)

    def validate[Q: Quantity](self, forecast: Forecast, state: State | Mapping[Q, Past]) -> None:
        """Check everything that `solve` would refuse, without solving.

        Raises:
            InputError: Something is missing, malformed or inconsistent.
        """
        case, _ = self._case(forecast, state)
        _native.check(json.dumps(case))

    def solve[Q: Quantity](
        self,
        forecast: Forecast,
        state: State | Mapping[Q, Past],
        *,
        start: Schedule | None = None,
        gap: float | None = None,
        time_limit: Duration = "60s",
        accuracy: Accuracy | None = None,
    ) -> Schedule:
        """Find a schedule that earns as much as possible.

        The result is verified: an independent simulation on finer time steps
        keeps every limit.

        Args:
            forecast: Intervals between decisions, and the values of inputs.
            state: Storage and the past at the start, by quantity. A `State` with a
                time also says where the schedule starts.
            start: An earlier schedule to improve on, also one that started earlier.
            gap: Require a bound within this share of the objective, such as 0.02.
            time_limit: Time for the search. The solver can overrun it a little.
            accuracy: Accuracy of the simulation in time.

        Raises:
            InfeasibleError: No schedule can keep every limit.
            NoSolutionError: No verified schedule was found, or none within the gap.
        """
        case, lowering = self._case(forecast, state)
        shift = 0.0
        if start is not None and start._clock.origin is not None:
            shift = lowering.forecast._clock.hours(start._clock.origin)
        solution = _native.solve(
            json.dumps(case),
            seconds=seconds(time_limit),
            gap=gap,
            accuracy=json.dumps(asdict(accuracy)) if accuracy is not None else None,
            start=start._solution if start is not None else None,
            shift=shift,
        )
        return Schedule(solution, lowering.forecast, lowering.names)

    def simulate[Q: Quantity, D: Decision](
        self, forecast: Forecast, state: State | Mapping[Q, Past], plan: Mapping[D, Data]
    ) -> Schedule:
        """Simulate given decisions without optimizing them.

        The plan states the flow of every unit and of every river that starts at a
        reservoir, and the opening of every gate. A reserve that it leaves out is 0.
        A unit runs while its flow is positive, unless the plan states `running`.
        The result need not keep the limits; see `Schedule.verified`.
        """
        case, lowering = self._case(forecast, state)
        known, starts = lowering.forecast, lowering.forecast._starts
        stated: dict[tuple[str, Part], list[float]] = {}
        for quantity, data in plan.items():
            values = known._held(data)
            row = [values.at(t) for t in starts]
            seen = quantity._subject
            if len(seen.parts) != 1 or any(v is None for v in row):
                raise InputError(f"the plan needs a value of {quantity!r} from the start")
            stated[seen.kind, seen.parts[0]] = [v for v in row if v is not None]

        def take(kind: str, part: Part) -> list[float]:
            if (kind, part) not in stated:
                raise InputError(f"the plan does not state {part.name}.{kind}")
            return stated.pop((kind, part))

        w, idle = lowering.network, [0.0] * len(starts)
        units = [Part("unit", unit.name) for plant in w.plants for unit in plant.units]
        flows = [take("flow", unit) for unit in units]
        running = [
            take("running", unit) if ("running", unit) in stated else flow
            for unit, flow in zip(units, flows, strict=True)
        ]
        controls: dict[str, Json] = {
            "unit_flow": flows,
            "commitment": [[v > 0 for v in row] for row in running],
            "river_withdrawal": [
                take("flow", Part("river", r.name)) if isinstance(r.source, Reservoir) else idle
                for r in w.rivers
            ],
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
        return Schedule(solution, lowering.forecast, lowering.names)

    def _case[Q: Quantity](
        self, forecast: Forecast, state: State | Mapping[Q, Past]
    ) -> tuple[dict[str, Json], Lowering]:
        if self.price is None:
            raise InputError("the watercourse needs a price")
        known = state if isinstance(state, State) else State(state)
        missing = [repr(i) for i in sorted(forecast._missing(self.inputs), key=repr)]
        lakes = [r for r in self._network.reservoirs if not known._gives(r.storage)]
        complaints = [f"the forecast does not give {', '.join(missing)}"] if missing else []
        if lakes:
            complaints.append(
                f"the state does not give {', '.join(repr(r.storage) for r in lakes)}"
            )
        if complaints:
            raise InputError("; ".join(complaints))
        if known.time is not None:
            forecast = forecast._since(known.time)
        past = Histories(known, forecast._clock, forecast._starts[0])
        lowering = Lowering(self._network, forecast, past)
        return lowering.json(self.price, self._rules, self.terminal_value), lowering

    def __repr__(self) -> str:
        w = self._network
        objects = (*w.reservoirs, *w.rivers, *w.tunnels, *w.plants, *w.reserves)
        return (
            f"{type(self).__name__}({', '.join(o.name for o in objects)}; "
            f"{len(self._rules)} limits)"
        )


def _members(cls: type) -> list[Member | Turbine | Pump]:
    """Components and limits of a class and those it extends. Later definitions replace earlier."""
    found: dict[str, object] = {}
    for base in reversed(cls.__mro__):
        if issubclass(base, Watercourse) and base is not Watercourse:
            found |= vars(base)
    values = [v for v in found.values() for v in (v if isinstance(v, (list, tuple)) else [v])]
    return [v for v in values if isinstance(v, (*_COMPONENTS, *_RULES, Turbine, Pump))]
