"""State a problem, a forecast and a state as a case of the core."""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from itertools import pairwise

import polars as pl

from ._data import Data, Held, Json, Table, hours, steps
from ._errors import InputError
from ._limits import AtMostOne, Limit, Rule
from .components import (
    Boundary,
    Component,
    Junction,
    Plant,
    Reservoir,
    River,
    RiverJunction,
    Tunnel,
)
from .quantities import (
    Always,
    At,
    Between,
    Every,
    LeastValue,
    Part,
    Rolling,
    Running,
    Subject,
    TerminalSum,
    TerminalValue,
    WaterValue,
)
from .state import Histories, History

CUBIC_METRES_PER_MM3 = 1e6


@dataclass(frozen=True)
class Watercourse:
    """All components of a problem, each once."""

    reservoirs: tuple[Reservoir, ...]
    boundaries: tuple[Boundary, ...]
    junctions: tuple[Junction, ...]
    rivers: tuple[River, ...]
    tunnels: tuple[Tunnel, ...]
    plants: tuple[Plant, ...]

    @classmethod
    def of(cls, components: Iterable[Component]) -> Watercourse:
        found: dict[tuple[str, str], Component] = {}

        def visit(component: Component) -> None:
            key = (type(component).__name__, component.name)
            if key in found:
                if found[key] is not component:
                    raise InputError(f"two components are named {component.name}")
                return
            found[key] = component
            if isinstance(component, (River, Tunnel, Plant)):
                visit(component.source)
                visit(component.target)
            if isinstance(component, (Tunnel, Plant)) and component.into:
                visit(component.into)

        for component in components:
            visit(component)

        def every[T: Component](kind: type[T]) -> tuple[T, ...]:
            return tuple(c for c in found.values() if isinstance(c, kind))

        return cls(
            every(Reservoir),
            every(Boundary),
            every(Junction),
            every(River),
            every(Tunnel),
            every(Plant),
        )

    def units_of(self, part: Part) -> list[Part]:
        """The units of a plant, which hold its past."""
        for plant in self.plants:
            if part.group == "plant" and plant.name == part.name:
                return [Part("unit", unit.name) for unit in plant.units]
        return [part]


def explain[T](name: str, state: Callable[[], T]) -> T:
    """Say which object an error concerns."""
    try:
        return state()
    except InputError as error:
        raise InputError(f"{name}: {error}") from None


@dataclass(frozen=True)
class Lowering:
    """Knows everything that turns expressions into numbers on the clock of a case."""

    watercourse: Watercourse
    forecast: Table
    end: float
    past: Histories
    names: dict[Limit, str] = field(default_factory=dict)
    """The name under which the core reports each limit."""

    @property
    def start(self) -> float:
        return self.forecast.times[0]

    @property
    def grid(self) -> list[float]:
        return [*self.forecast.times, self.end]

    def json(
        self, price: Data, rules: Sequence[Rule], terminal: TerminalValue | None
    ) -> dict[str, Json]:
        system = self.system(rules)
        groups = self.terminal(terminal, system) if terminal is not None else []
        case: dict[str, Json] = {
            "system": system,
            "grid": self.grid,
            "prices": explain("price", lambda: self.values(price)),
            "limits": self.limits([rule for rule in rules if isinstance(rule, Limit)]),
            "terminal_values": groups,
        }
        if self.past.state._previous_hours is not None:
            case["previous_interval_hours"] = self.past.state._previous_hours
        if unused := self.past.unused():
            raise InputError(f"the state gives {', '.join(unused)}, which the problem lacks")
        return case

    def values(self, data: Data) -> Json:
        return self.forecast.held(data).json()

    def system(self, rules: Sequence[Rule]) -> dict[str, list[dict[str, Json]]]:
        w, past, values = self.watercourse, self.past, self.values

        def stated(
            component: Reservoir | Boundary | Junction | River | Tunnel | Plant,
        ) -> dict[str, Json]:
            return explain(component.name, lambda: component._json(values))

        reservoirs = []
        for lake in w.reservoirs:
            initial, history = past.storage(Part("reservoir", lake.name))
            reservoirs.append(
                {**stated(lake), "initial_storage": initial, "history": history.json()}
            )
        units = []
        for plant in w.plants:
            for unit in plant.units:
                part = Part("unit", unit.name)
                history = {
                    "on": past.get("running", part).json(),
                    "flow": past.get("flow", part).json(),
                    "power": past.get("power", part).json(),
                }
                units.append(
                    {
                        **explain(unit.name, lambda u=unit, p=plant: u._json(p.name, values)),
                        "history": history,
                    }
                )
        tunnels = []
        for tunnel in w.tunnels:
            data = stated(tunnel)
            opening = past.get("opening", Part("tunnel", tunnel.name))
            if tunnel._gate:
                data["gate"] = {**tunnel._gate._json(), "history": opening.json()}
            past.get("flow", Part("tunnel", tunnel.name))
            tunnels.append(data)
        rivers = []
        for river in w.rivers:
            flow = past.get("flow", Part("river", river.name))
            past.get("flow", Part("river", river.name, arriving=True))
            rivers.append({**stated(river), "history": flow.json()})
        exclusions, waits = [], []
        for rule in rules:
            if isinstance(rule, AtMostOne):
                groups = [[unit.name for unit in group] for group in rule.groups]
                name = f"at most one of {groups}"
                exclusions.append({"name": name, "groups": groups})
            elif not isinstance(rule, Limit):
                waits.append(
                    {
                        "tunnels": [gate.name for gate in rule.gates],
                        "plants": [plant.name for plant in rule.plants],
                        "hours": hours(rule.wait),
                    }
                )
        return {
            "reservoirs": reservoirs,
            "boundaries": [stated(b) for b in w.boundaries],
            "junctions": [stated(j) for j in w.junctions],
            "rivers": rivers,
            "tunnels": tunnels,
            "plants": [stated(p) for p in w.plants],
            "units": units,
            "commitment_exclusions": exclusions,
            "closure_waits": waits,
        }

    # Water values

    def terminal(
        self, value: TerminalValue, system: dict[str, list[dict[str, Json]]]
    ) -> list[Json]:
        """Slopes of single storages go to their components, and cuts to groups."""
        groups: list[Json] = []
        valued: set[Part] = set()
        for term in value.terms if isinstance(value, TerminalSum) else (value,):
            cuts = term.cuts if isinstance(term, LeastValue) else (term,)
            parts = list(dict.fromkeys(part for cut in cuts for part, _ in cut.slopes))
            for part in parts:
                if part in valued:
                    raise InputError(f"terminal value: {part.name}.storage is valued twice")
                valued.add(part)
            if isinstance(term, WaterValue):
                for part, slope in term.slopes:
                    rows = system["rivers" if part.group == "river" else "reservoirs"]
                    row = next((r for r in rows if r["name"] == part.name), None)
                    if row is None:
                        raise InputError(f"terminal value: the problem has no {part.name}")
                    row["water_value"] = slope
                continue
            if any(part.group == "river" for part in parts):
                raise InputError(
                    "terminal value: add the value of water in rivers outside minimum()"
                )
            groups.append(
                {
                    "name": f"terminal value {len(groups) + 1}",
                    "slices": [{"cuts": [_cut(cut, parts) for cut in cuts]}],
                }
            )
        return groups

    # Limits

    def limits(self, limits: Sequence[Limit]) -> list[Json]:
        names: dict[str, int] = {}
        stated: list[Json] = []
        for limit in limits:
            count = names[limit.name] = names.get(limit.name, 0) + 1
            name = limit.name if count == 1 else f"{limit.name} ({count})"
            row = explain(name, lambda limit=limit, name=name: self.limit(limit, name))
            self.names[limit] = name
            if row is not None:
                stated.append(row)
        return stated

    def limit(self, limit: Limit, name: str) -> Json:
        seen = limit.subject
        row: dict[str, Json] = {
            "name": name,
            "quantity": self.quantity(seen),
            "measure": seen.measure,
        }
        full: list[float] | None = None
        match seen.window:
            case None:
                pass
            case Always():
                row["window"] = "always"
            case At(time):
                row["window"] = {"at": self.forecast.clock.hours(time)}
            case Rolling(length):
                row["window"] = {"rolling": hours(length)}
                full = [0.0, hours(length)]
            case Between(a, b):
                full = [self.forecast.clock.hours(a), self.forecast.clock.hours(b)]
                row["window"] = {"periods": full}
            case Every() as every:
                full, assessed = self.periods(seen, every)
                if len(assessed) < 2:
                    return None
                row["window"] = {"periods": assessed}
        # An amount in m³ or MWh is a mean of m³/s or MW over the window.
        unit = (1 / 3600 if seen.kind == "flow" else 1.0) if seen.amount else 1.0
        edges = full if seen.amount else None
        allowance = limit.allowance
        if allowance is not None and edges is not None:
            allowance *= unit / max(b - a for a, b in pairwise(edges))
        for side, bound in (("min", limit.lower), ("max", limit.upper)):
            if bound is None:
                continue
            value = self.forecast.held(bound)
            if edges is not None:
                value = value.per_hour(edges).scaled(unit)
            row[side] = value.json()
            if limit.price is not None:
                price = {"value": value.json(), "price": self.values(limit.price)}
                row[side] = price if allowance is None else {**price, "allowance": allowance}
        if limit.condition is not None:
            if isinstance(limit.condition, Running):
                row["when"] = {"running": limit.condition._subject.parts[0].name}
            else:
                row["when"] = {"starting": limit.condition.part.name}
        history = self.past.limit(name)
        if seen.kind == "flow" and not history.times:
            history = self.summed_past(seen)
        if history.times:
            row["history"] = history.json()
        return row

    def quantity(self, seen: Subject) -> Json:
        names = [p.name for p in seen.parts]
        match seen.kind:
            case "flow":
                return {
                    "flow": {
                        "through": [p.name for p in seen.parts if not p.arriving],
                        "arriving": [p.name for p in seen.parts if p.arriving],
                        "inflow": _sum([self.forecast.held(a) for a in seen.added]).json(),
                    }
                }
            case "head":
                return {"head": {"from": names[0], "to": names[1]}}
            case "power" | "open_gates":
                return {seen.kind: names}
            case _:
                return {seen.kind: names[0]}

    def periods(self, seen: Subject, every: Every) -> tuple[list[float], list[float]]:
        """Edges of the calendar periods, and of those that can be assessed."""
        clock = self.forecast.clock
        full = clock.periods(every.length, self.start, self.end)
        edges = list(full)
        if seen.measure == "range":
            # The part inside the horizon counts.
            edges[0] = max(edges[0], self.start)
            return full, edges
        begins = edges[0] < self.start and not self.known(seen, edges[0])
        ends = edges[-1] > self.end
        if every.partial == "error" and (begins or ends):
            a, b = (edges[0], edges[1]) if begins else (edges[-2], edges[-1])
            why = "begins in an unknown past" if begins else "ends after the forecast"
            raise InputError(
                f"the period from {clock.time(a)} to {clock.time(b)} {why}; "
                "pass partial='clip' to assess the known part or partial='drop' to skip it"
            )
        if every.partial == "clip":
            edges[0] = self.start if begins else edges[0]
            edges[-1] = self.end if ends else edges[-1]
        else:
            edges = edges[1 if begins else 0 : -1 if ends else None]
        return full, edges

    def known(self, seen: Subject, time: float) -> bool:
        """Whether the past of a flow or power is known from `time` on."""
        if seen.kind not in ("flow", "power"):
            return False
        parts = [unit for part in seen.parts for unit in self.watercourse.units_of(part)]
        return all(self.past.get(seen.kind, part).reaches(time) for part in parts)

    def summed_past(self, seen: Subject) -> History:
        """Past of a sum with tunnels or arrivals, which have no history of their own."""
        if not any(p.arriving or p.group == "tunnel" for p in seen.parts) or seen.added:
            return History()
        parts = [unit for part in seen.parts for unit in self.watercourse.units_of(part)]
        terms = [self.past.get("flow", part) for part in parts]
        if not all(term.times for term in terms):
            return History()
        first = max(term.times[0] for term in terms)
        edges = sorted({t for term in terms for t in term.times if t >= first})
        return History(
            tuple(edges),
            tuple(math.fsum(term.at(a) for term in terms) for a, _ in pairwise(edges)),
        )


def _cut(cut: WaterValue, parts: Sequence[Part]) -> Json:
    slopes = dict(cut.slopes)
    return {
        "rhs": cut.constant,
        "storage": {
            p.name: {
                "reference_mm3": 0.0,
                "value_per_mm3": slopes.get(p, 0.0) * CUBIC_METRES_PER_MM3,
            }
            for p in parts
        },
    }


def _sum(terms: Sequence[Held]) -> Held:
    changes = sorted({t for term in terms for t in term.times} or {-math.inf})
    total: dict[float, float] = {}
    for time in changes:
        values = [term.at(time) for term in terms]
        if any(v is None for v in values):
            continue
        total[time] = math.fsum(v for v in values if v is not None)
    return steps(total)


def columns(watercourse: Watercourse, price: Data, rules: Sequence[Rule]) -> set[str]:
    """Names of the forecast columns that a problem reads."""
    found: set[str] = {"time"}

    def note(data: Data | None) -> Json:
        if isinstance(data, pl.Expr):
            found.update(data.meta.root_names())
        return 0.0

    note(price)
    w = watercourse
    for component in (*w.reservoirs, *w.boundaries, *w.junctions, *w.rivers, *w.tunnels, *w.plants):
        component._json(note)
    for plant in w.plants:
        for unit in plant.units:
            unit._json(plant.name, note)
    for rule in rules:
        if isinstance(rule, Limit):
            for data in (rule.lower, rule.upper, rule.price, *rule.subject.added):
                note(data)
    return found


__all__ = ["Lowering", "RiverJunction", "Watercourse", "columns"]
