"""Measured curves, and what water passes in tunnels, gates and outlets."""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Literal

from . import _native
from ._clock import Duration, hours
from ._json import Json


@dataclass(frozen=True)
class Polynomial:
    """A level that is `elevation + slope·v + curvature·v²` at `v` m³ above a reference."""

    reference_volume: float
    elevation: float
    slope: float
    curvature: float = 0.0

    def _json(self) -> dict[str, Json]:
        return {
            "kind": "polynomial",
            "reference_volume": self.reference_volume,
            "elevation": self.elevation,
            "slope": self.slope,
            "curvature": self.curvature,
        }


type Curve = Mapping[float, float] | Mapping[int, float]
"""Measured points `{x: y}`, joined by straight lines."""


def curve(points: Curve) -> dict[str, Json]:
    ordered = sorted(points.items())
    return {"x": [x for x, _ in ordered], "y": [y for _, y in ordered]}


@dataclass(frozen=True)
class Section:
    """Cross-section: width in m by height in m above the floor."""

    width: Curve
    open_top: bool = False

    @classmethod
    def rectangle(cls, width: float, height: float) -> Section:
        return cls({0.0: width, height: width})

    @classmethod
    def circle(cls, diameter: float) -> Section:
        width = json.loads(_native.circle(diameter))["width"]
        return cls(dict(zip(width["x"], width["y"], strict=True)))

    @classmethod
    def channel(cls, width: float) -> Section:
        """Vertical walls without a roof."""
        return cls({0.0: width, 1.0: width}, open_top=True)

    def _json(self) -> Json:
        return {"width": curve(self.width), "open_top": self.open_top}


@dataclass(frozen=True)
class Loss:
    """Loses `factor` · Q|Q| metres at every level. As a gate, that divided by the opening."""

    factor: float
    gate: bool = False

    def _json(self) -> Json:
        return {"kind": "loss", "factor": self.factor, "movable": self.gate}


@dataclass(frozen=True)
class Sill:
    """A crest at a level in m that water passes without loss."""

    level: float

    def _json(self) -> Json:
        return {"kind": "sill", "level": self.level}


@dataclass(frozen=True)
class Strickler:
    """Friction by length in m and Strickler coefficient in m^(1/3)/s."""

    length: float
    coefficient: float


@dataclass(frozen=True)
class Reach:
    """A uniform reach with a level floor (m). `friction` may be its known loss factor."""

    floor: float
    section: Section
    friction: Strickler | float

    def _json(self) -> Json:
        f = self.friction
        friction: Json = (
            {"strickler": {"length": f.length, "coefficient": f.coefficient}}
            if isinstance(f, Strickler)
            else {"full_loss": {"factor": f}}
        )
        floor, section = self.floor, self.section._json()
        return {"kind": "reach", "floor": floor, "section": section, "friction": friction}


@dataclass(frozen=True)
class Orifice:
    """An inlet, weir or orifice with its floor in m. As a gate, its upper edge moves."""

    floor: float
    section: Section
    contraction: float = 2 / 3
    gate: bool = False

    def _json(self) -> Json:
        return {
            "kind": "opening",
            "floor": self.floor,
            "section": self.section._json(),
            "contraction": self.contraction,
            "movable": self.gate,
        }


@dataclass(frozen=True)
class Rating:
    """Measured free discharge, m³/s by level in m. A gate has one curve per opening."""

    discharge: Curve | Mapping[float, Curve]

    def _json(self) -> Json:
        by_opening: dict[float, Curve] = {}
        single: dict[float, float] = {}
        for key, value in self.discharge.items():
            if isinstance(value, Mapping):
                by_opening[key] = value
            else:
                single[key] = value
        if single:
            by_opening[1.0] = single
        openings = sorted(by_opening)
        curves = [curve(by_opening[b]) for b in openings]
        return {"kind": "rating", "openings": openings, "discharge": curves}


@dataclass(frozen=True)
class Channel:
    """Measured flow, m³/s by level difference in m, one curve per level on one side."""

    flow: Mapping[float, Curve]
    levels: Literal["upstream", "downstream"] = "downstream"

    def _json(self) -> Json:
        levels = sorted(self.flow)
        loss = [curve({q: h for h, q in self.flow[level].items()}) for level in levels]
        return {"kind": "measured_loss", "reference": self.levels, "levels": levels, "loss": loss}


type Element = Loss | Sill | Reach | Orifice | Rating | Channel
type Passage = Element | Sequence[Element]
"""What water passes, in order from the source to the target."""


def passage(elements: Passage) -> Json:
    if isinstance(elements, (Loss, Sill, Reach, Orifice, Rating, Channel)):
        elements = [elements]
    return [element._json() for element in elements]


@dataclass(frozen=True)
class Gate:
    """Where a gate can stand: openings from 0 to 1, and ranges `(least, greatest)`."""

    openings: Sequence[float | tuple[float, float]]
    movement_cost: float = 0.0
    """Cost of moving from shut to fully open. Part of the way costs that part."""

    def _json(self) -> dict[str, Json]:
        openings: list[Json] = [
            {"min": o[0], "max": o[1]} if isinstance(o, tuple) else o for o in self.openings
        ]
        return {"openings": openings, "adjustment_cost": self.movement_cost}


@dataclass(frozen=True)
class Quadratic:
    """Efficiency that falls with the square of the distance from the best point."""

    peak: float
    best_flow: float = 0.0
    flow_curvature: float = 0.0
    best_head: float = 0.0
    head_curvature: float = 0.0

    def _json(self) -> Json:
        return {
            "kind": "quadratic",
            "peak": self.peak,
            "best_flow": self.best_flow,
            "flow_curvature": self.flow_curvature,
            "best_head": self.best_head,
            "head_curvature": self.head_curvature,
        }


@dataclass(frozen=True)
class Hill:
    """Measured efficiency by discharge in m³/s, one curve for each net head in m."""

    efficiency: Mapping[float, Curve]
    flow: Mapping[float, tuple[float, float]] | None = None
    """Range of discharge at each head. By default, that of the curve."""
    interpolation: Literal["linear", "pchip"] = "linear"
    extrapolate_head: Literal["error", "linear", "constant"] = "error"
    extrapolate_flow: Literal["error", "linear"] = "error"

    def _json(self) -> Json:
        heads = sorted(self.efficiency)
        ranges = self.flow or {h: (min(c), max(c)) for h, c in self.efficiency.items()}
        return {
            "kind": "table",
            "heads": heads,
            "curves": [curve(self.efficiency[h]) for h in heads],
            "flow": [{"min": ranges[h][0], "max": ranges[h][1]} for h in heads],
            "options": {
                "interpolation": self.interpolation,
                "head_extrapolation": self.extrapolate_head,
                "discharge_extrapolation": self.extrapolate_flow,
            },
        }


@dataclass(frozen=True)
class PumpCurve:
    """A fixed-speed pump: `{lift in m: (discharge in m³/s, efficiency)}`."""

    points: Mapping[float, tuple[float, float]]

    def _json(self) -> Json:
        heads = sorted(self.points)
        extrapolation = "constant" if len(heads) == 1 else "error"
        return {
            "heads": heads,
            "discharge": [self.points[h][0] for h in heads],
            "efficiency": [self.points[h][1] for h in heads],
            "head_extrapolation": extrapolation,
        }


@dataclass(frozen=True)
class Spread:
    """Travel times that vary: the share of the water between consecutive times."""

    times: Sequence[Duration]
    shares: Sequence[float]

    def _json(self, flow: float) -> Json:
        edges = [hours(t) for t in self.times]
        return {"reference_flow": flow, "edges": edges, "weights": list(self.shares)}


type Delay = Duration | Spread | Mapping[float, Spread]
"""Travel time: fixed, spread out, or spread out differently at each flow in m³/s."""


def transport(delay: Delay) -> Json:
    if isinstance(delay, Spread):
        return {"kind": "distributed", "curves": [delay._json(0.0)]}
    if isinstance(delay, Mapping):
        curves: list[Json] = [spread._json(flow) for flow, spread in sorted(delay.items())]
        return {"kind": "distributed", "curves": curves}
    return {"kind": "fixed", "delay": hours(delay)}
