"""State a case in the form that the core reads."""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from itertools import pairwise

from ._clock import hours
from ._errors import InputError
from ._forecast import Forecast
from ._json import Json
from ._limits import AtMostOne, Limit, Rule
from ._state import Histories, History
from .components import (
    Boundary,
    Component,
    Plant,
    Reserve,
    Reservoir,
    River,
    Tunnel,
)
from .expected import Data, Held, total
from .quantities import (
    Always,
    At,
    Between,
    Every,
    JointValue,
    LeastValue,
    Part,
    PricedValue,
    Rolling,
    Running,
    Subject,
    TerminalSum,
    TerminalValue,
    WaterValue,
)

CUBIC_METRES_PER_MM3 = 1e6


@dataclass(frozen=True)
class Network:
    """All components of a watercourse, each once."""

    reservoirs: tuple[Reservoir, ...]
    boundaries: tuple[Boundary, ...]
    rivers: tuple[River, ...]
    tunnels: tuple[Tunnel, ...]
    plants: tuple[Plant, ...]
    reserves: tuple[Reserve, ...]

    @classmethod
    def of(cls, components: Iterable[Component]) -> Network:
        found: dict[tuple[str, str], Component] = {}

        def visit(component: Component) -> None:
            key = (type(component).__name__, component.name)
            if key in found:
                if found[key] is not component:
                    raise InputError(
                        f"two components are named {component.name}; a setting such as "
                        "start_cost() makes a changed copy, so use it where the component is made"
                    )
                return
            found[key] = component
            if isinstance(component, (River, Tunnel, Plant)):
                visit(component.source)
                visit(component.target)
            if isinstance(component, (Tunnel, Plant)) and component._into:
                visit(component._into)

        for component in components:
            visit(component)

        def every[T: Component](kind: type[T]) -> tuple[T, ...]:
            return tuple(c for c in found.values() if isinstance(c, kind))

        return cls(
            every(Reservoir),
            every(Boundary),
            every(River),
            every(Tunnel),
            every(Plant),
            every(Reserve),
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

    network: Network
    forecast: Forecast
    past: Histories
    names: dict[Limit, str] = field(default_factory=dict)
    """The name under which the core reports each limit."""

    @property
    def start(self) -> float:
        return self.forecast._starts[0]

    @property
    def end(self) -> float:
        return self.forecast._end

    @property
    def grid(self) -> list[float]:
        return self.forecast._grid

    def json(
        self, price: Data, rules: Sequence[Rule], terminal: TerminalValue | None
    ) -> dict[str, Json]:
        stated = [rule for rule in rules if isinstance(rule, Limit)]
        reserved = [limit for limit in stated if limit.subject.kind == "reserve"]
        limits = [limit for limit in stated if limit.subject.kind != "reserve"]
        system = self.system(rules)
        groups = self.terminal(terminal, system) if terminal is not None else []
        case: dict[str, Json] = {
            "system": system,
            "grid": self.grid,
            "prices": explain("price", lambda: self.values(price)),
            "limits": self.limits(limits),
            "terminal_values": groups,
            "reserve_groups": self.reserves(reserved),
        }
        if self.past.state._previous_hours is not None:
            case["previous_interval_hours"] = self.past.state._previous_hours
        if unused := self.past.unused():
            raise InputError(f"the case observes {', '.join(unused)}, which the watercourse lacks")
        return case

    def values(self, data: Data) -> Json:
        known = self.forecast._held(data)
        if any(math.isinf(v) for v in known.values):
            raise InputError("only a limit can be infinite")
        return known.json()

    def bound(self, limit: Limit, data: Data, *, least: bool) -> Held:
        """The value of a limit, in its own unit. Infinity says that nothing is limited."""
        known = self.forecast._held(data)
        nothing = -math.inf if least else math.inf
        if any(math.isinf(v) and v != nothing for v in known.values):
            raise InputError(f"no value can be {'at least' if least else 'at most'} {-nothing}")
        return known

    def reserve_bound(self, limit: Limit, data: Data, *, least: bool) -> Json:
        """As `bound`, for a reserve: at least nothing, and at most all of its units."""
        known = self.bound(limit, data, least=least)
        reserve = next(r for r in self.network.reserves if r.name == limit.subject.parts[0].name)
        most = math.fsum(unit._power[1] for unit in reserve.units)
        whole = 0.0 if least else most
        values = tuple(whole if math.isinf(v) else v for v in known.values)
        return Held(known.times, values).json()

    def system(self, rules: Sequence[Rule]) -> dict[str, list[dict[str, Json]]]:
        w, past, values = self.network, self.past, self.values

        def stated(
            component: Reservoir | Boundary | River | Tunnel | Plant,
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
                name = rule.label or f"at most one of {groups}"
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
            priced = levels(term)
            slopes = [cut.slopes for _, cuts in priced for cut in cuts]
            parts = list(dict.fromkeys(part for cut in slopes for part, _ in cut))
            for part in parts:
                if part in valued:
                    raise InputError(
                        f"{part.name} is valued twice: expect its water_value, "
                        "or a future_income from its storage"
                    )
                valued.add(part)
            if isinstance(term, WaterValue) and not term.inflow:
                for part, slope in term.slopes:
                    self.valued(system, part)["water_value"] = slope
                continue
            if any(part.group == "river" for part in parts):
                raise InputError(
                    "future_income: value water in rivers by minimum(..., transit=), "
                    "or expect their water_value"
                )
            group: dict[str, Json] = {
                "name": f"future income {len(groups) + 1}",
                "slices": [
                    {
                        **({} if price is None else {"price": price}),
                        "cuts": [_cut(cut, parts) for cut in cuts],
                    }
                    for price, cuts in priced
                ],
            }
            if isinstance(term, (LeastValue, PricedValue)) and term.transit:
                transit: dict[str, Json] = {}
                for river, lake in term.transit:
                    if river._part in valued:
                        raise InputError(f"{river!r} is valued twice")
                    valued.add(river._part)
                    self.valued(system, river._part)
                    transit[river._part.name] = lake._subject.parts[0].name
                group["transit_to"] = transit
            groups.append(group)
        return groups

    def valued(self, system: dict[str, list[dict[str, Json]]], part: Part) -> dict[str, Json]:
        """The component whose water has a value."""
        rows = system["rivers" if part.group == "river" else "reservoirs"]
        row = next((r for r in rows if r["name"] == part.name), None)
        if row is None:
            raise InputError(f"future_income: the watercourse has no {part.name}")
        return row

    # Reserves

    def reserves(self, limits: Sequence[Limit]) -> list[Json]:
        """Reserves with their obligations and greatest offers."""
        rows = {
            r.name: explain(r.name, lambda r=r: r._json(self.values)) for r in self.network.reserves
        }
        for limit in limits:
            part = limit.subject.parts[0]
            if part.name not in rows:
                raise InputError(f"{limit.name}: the watercourse has no reserve {part.name}")
            row = rows[part.name]
            self.names[limit] = limit.name
            for bound, key in ((limit.lower, "requirement"), (limit.upper, "max")):
                if bound is None:
                    continue
                if f"{part.direction}_{key}" in row:
                    raise InputError(f"{limit.name}: {limit.subject!r} already has such a limit")
                least = key == "requirement"
                row[f"{part.direction}_{key}"] = explain(
                    limit.name,
                    lambda limit=limit, b=bound, least=least: self.reserve_bound(
                        limit, b, least=least
                    ),
                )
            if limit.lower is None:
                if limit.price is not None:
                    raise InputError(f"{limit.name}: only a missing reserve can have a price")
                continue
            price = self.values(limit.price) if limit.price is not None else None
            if row.setdefault("shortfall_cost", price) != price:
                raise InputError(
                    f"{limit.name}: a missing reserve costs the same up and down, "
                    "or is ruled out in both"
                )
        return [*rows.values()]

    # Limits

    def limits(self, limits: Sequence[Limit]) -> list[Json]:
        stated: list[Json] = []
        for limit in limits:
            name = limit.name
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
                row["window"] = {"at": self.forecast._clock.hours(time)}
            case Rolling(length):
                row["window"] = {"rolling": hours(length)}
                full = [0.0, hours(length)]
            case Between(a, b):
                full = [self.forecast._clock.hours(a), self.forecast._clock.hours(b)]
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
            value = self.bound(limit, bound, least=side == "min")
            if value.constant and math.isinf(value.values[0]):
                continue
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
        parts = [unit for part in seen.parts for unit in self.network.units_of(part)]
        history = self.past.limit(name, parts)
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
                        "inflow": self.added(seen).json(),
                    }
                }
            case "head":
                return {"head": {"from": names[0], "to": names[1]}}
            case "power" | "open_gates":
                return {seen.kind: names}
            case _:
                return {seen.kind: names[0]}

    def added(self, seen: Subject) -> Held:
        """Known flow in a sum."""
        terms = [self.forecast._held(data) for data in (0.0, *seen.added)]
        return total(terms)

    def periods(self, seen: Subject, every: Every) -> tuple[list[float], list[float]]:
        """Edges of the calendar periods, and of those that can be assessed."""
        clock = self.forecast._clock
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
            why = "begins in an unknown past" if begins else "ends after the case"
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
        parts = [unit for part in seen.parts for unit in self.network.units_of(part)]
        return all(self.past.get(seen.kind, part).reaches(time) for part in parts)

    def summed_past(self, seen: Subject) -> History:
        """Past of a sum with tunnels or arrivals, which have no history of their own."""
        if not any(p.arriving or p.group == "tunnel" for p in seen.parts) or seen.added:
            return History()
        parts = [unit for part in seen.parts for unit in self.network.units_of(part)]
        terms = [self.past.get("flow", part) for part in parts]
        if not all(term.times for term in terms):
            return History()
        first = max(term.times[0] for term in terms)
        edges = sorted({t for term in terms for t in term.times if t >= first})
        return History(
            tuple(edges),
            tuple(math.fsum(term.at(a) for term in terms) for a, _ in pairwise(edges)),
        )


def levels(
    value: WaterValue | JointValue,
) -> list[tuple[float | None, tuple[WaterValue, ...]]]:
    """Cuts by price, or for every price."""
    if isinstance(value, PricedValue):
        return [(price, least.cuts) for price, least in value.levels]
    return [(None, value.cuts if isinstance(value, LeastValue) else (value,))]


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
        "inflow_per_mm3": {p.name: slope * CUBIC_METRES_PER_MM3 for p, slope in cut.inflow},
    }
