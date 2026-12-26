"""A scheduling problem, and how to solve or simulate it."""

from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass

import polars as pl

from . import _native
from ._case import Lowering, Watercourse, columns
from ._data import Data, Duration, Json, Table, Time, seconds
from ._errors import InputError
from ._limits import Rule
from .components import Component, Reservoir
from .quantities import Flow, Opening, Part, Running, TerminalValue
from .schedule import Schedule
from .state import Histories, State

type Forecast = pl.DataFrame | Mapping[str, object]
"""A table with a column `time`, whose rows are the intervals between decisions."""

type Decision = Flow | Running | Opening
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


class Problem:
    """A watercourse, what restricts it, and what its water and power are worth.

    A problem never changes. It holds no forecast and no state, so one problem
    serves every run, and calls may run in parallel.
    """

    def __init__(
        self,
        components: Iterable[Component],
        *,
        price: Data,
        limits: Iterable[Rule] = (),
        terminal_value: TerminalValue | None = None,
    ) -> None:
        """
        Args:
            components: Parts of the watercourse. Those that they refer to are included.
            price: Price of electricity, currency/MWh.
            limits: Restrictions on operation, and prices of exceeding them.
            terminal_value: Income after the horizon from the water that is left.
        """
        self._components = tuple(components)
        self._watercourse = Watercourse.of(self._components)
        self._price = price
        self._limits = tuple(limits)
        self._terminal_value = terminal_value
        if wrong := [rule for rule in self._limits if isinstance(rule, bool)]:
            raise InputError(
                f"{wrong[0]} is not a limit; comparing two quantities only says if they are equal"
            )

    def with_limits(self, *limits: Rule) -> Problem:
        """The same problem with more limits."""
        return Problem(
            self._components,
            price=self._price,
            limits=(*self._limits, *limits),
            terminal_value=self._terminal_value,
        )

    @property
    def columns(self) -> set[str]:
        """Names of the forecast columns that the problem reads."""
        return columns(self._watercourse, self._price, self._limits)

    def solve(
        self,
        forecast: Forecast,
        state: State,
        *,
        until: Time | None = None,
        start: Schedule | None = None,
        gap: float | None = None,
        time_limit: Duration = "60s",
        accuracy: Accuracy | None = None,
    ) -> Schedule:
        """Find a schedule that earns as much as possible.

        The result is verified: an independent simulation on finer time steps
        keeps every limit.

        Args:
            forecast: Known data over time. Decisions can change at each row.
            state: The watercourse at the time of the first row.
            until: End of the last row. By default, it is as long as the one before.
            start: An earlier schedule to improve on, also one that started earlier.
            gap: Require a bound within this share of the objective, such as 0.02.
            time_limit: Time for the search. The solver can overrun it a little.
            accuracy: Accuracy of the simulation in time.

        Raises:
            InfeasibleError: No schedule can keep every limit.
            NoSolutionError: No verified schedule was found, or none within the gap.
        """
        table, case, lowering = self._case(forecast, state, until)
        shift = 0.0
        if start is not None and start._clock.origin is not None:
            shift = table.clock.hours(start._clock.origin)
        solution = _native.solve(
            json.dumps(case),
            seconds=seconds(time_limit),
            gap=gap,
            accuracy=json.dumps(asdict(accuracy)) if accuracy is not None else None,
            start=start._solution if start is not None else None,
            shift=shift,
        )
        return Schedule(solution, table, lowering.names)

    def simulate[D: Decision](
        self, forecast: Forecast, state: State, plan: Mapping[D, Data], *, until: Time | None = None
    ) -> Schedule:
        """Simulate given decisions without optimizing them.

        The plan states the flow of every unit and of every river that starts at a
        reservoir, and the opening of every gate. A unit runs while its flow is
        positive, unless the plan states `running`. The result need not keep the
        limits; see `Schedule.verified`.
        """
        table, case, lowering = self._case(forecast, state, until)
        stated: dict[tuple[str, Part], list[float]] = {}
        for quantity, data in plan.items():
            values = table.held(data)
            row = [values.at(t) for t in table.times]
            seen = quantity._subject
            if len(seen.parts) != 1 or any(v is None for v in row):
                raise InputError(f"the plan needs a value of {quantity!r} from the start")
            stated[seen.kind, seen.parts[0]] = [v for v in row if v is not None]

        def take(kind: str, part: Part) -> list[float]:
            if (kind, part) not in stated:
                raise InputError(f"the plan does not state {part.name}.{kind}")
            return stated.pop((kind, part))

        w, idle = lowering.watercourse, [0.0] * len(table.times)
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
                take("opening", Part("tunnel", t.name)) if t._gate else [1.0] * len(table.times)
                for t in w.tunnels
            ],
        }
        if stated:
            names = ", ".join(f"{part.name}.{kind}" for kind, part in stated)
            raise InputError(f"{names} cannot be prescribed: it follows from the other decisions")
        solution = _native.simulate(json.dumps(case), json.dumps(controls))
        return Schedule(solution, table, lowering.names)

    def _case(
        self, forecast: Forecast, state: State, until: Time | None
    ) -> tuple[Table, dict[str, Json], Lowering]:
        table = Table.read(forecast)
        if until is not None:
            end = table.clock.hours(until)
        elif len(table.times) > 1:
            end = 2 * table.times[-1] - table.times[-2]
        else:
            raise InputError("a forecast with one row needs the time `until` which it holds")
        past = Histories(state, table.clock, table.times[0])
        lowering = Lowering(self._watercourse, table, end, past)
        return table, lowering.json(self._price, self._limits, self._terminal_value), lowering

    def __repr__(self) -> str:
        w = self._watercourse
        objects = (*w.reservoirs, *w.rivers, *w.tunnels, *w.plants)
        return f"Problem({', '.join(o.name for o in objects)}; {len(self._limits)} limits)"
