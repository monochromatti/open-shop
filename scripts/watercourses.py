"""Synthetic watercourses for benchmarks, as native case JSON.

`CASES` maps a name to a function of the horizon in whole hours. Prices are in
EUR/MWh, volumes in m³, levels in m, flows in m³/s, and delays in hours.

Water left at the end is worth what it can still produce at the mean price:
9.81 * head * efficiency / 3600 kWh/m³ for every plant below the reservoir.
"""

import json
import math
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "examples/data"
MEAN_PRICE = 60.0


def prices(hours):
    values = [
        MEAN_PRICE + 45 * math.sin((t - 8) * math.pi / 12) + 12 * math.sin(t * math.pi / 6)
        for t in range(hours)
    ]
    return {"times": list(range(hours)), "values": values}


def water_value(*heads, efficiency=0.9):
    """Value of stored water (EUR/m³) that passes plants with these heads."""
    return round(MEAN_PRICE * 9.81 * efficiency * sum(heads) / 3600 / 1000, 5)


def lake(name, low, high, bottom, top, start, value, inflow=0.0):
    """A lake whose level rises linearly from `bottom` to `top`."""
    return {
        "name": name,
        "storage": {"min": low, "max": high},
        "initial_storage": start,
        "water_value": value,
        "inflow": inflow,
        "level": {
            "kind": "polynomial",
            "reference_volume": low,
            "elevation": bottom,
            "slope": (top - bottom) / (high - low),
            "curvature": 0.0,
        },
    }


def unit(name, plant, flow, head, startup, peak=0.92):
    """A Francis-like unit: 40% minimum flow, best at 80%, off at the start."""
    best = 0.8 * flow
    return {
        "name": name,
        "plant": plant,
        "flow": {"min": 0.4 * flow, "max": flow},
        "power": {"min": 0.0, "max": round(9.81e-3 * flow * 1.1 * head, 1)},
        "head": {"min": 0.6 * head, "max": 1.3 * head},
        # Loses 0.1 of efficiency between best flow and minimum flow.
        "efficiency": {
            "kind": "quadratic",
            "peak": peak,
            "best_flow": best,
            "flow_curvature": 0.1 / (best - 0.4 * flow) ** 2,
        },
        "switching": {"startup_cost": startup},
        "history": {"on": {"times": [-1.0, 0.0], "values": [0]}},
    }


def tunnel(name, source, target, capacity, loss_factor, **gate):
    """A tunnel full of water, with an adjustable gate if `gate` describes one."""
    passage = [{"kind": "loss", "factor": loss_factor, "movable": bool(gate)}]
    fields = {"gate": gate} if gate else {}
    return {
        "name": name,
        "source": source,
        "target": target,
        "capacity": capacity,
        "passage": passage,
        **fields,
    }


def spillway(name, source, target, crest, width):
    """A broad crest, and the river into which water falls over it."""
    section = {"width": {"x": [0.0, 1.0], "y": [width, width]}, "open_top": True}
    return (
        {
            "name": f"{name} crest",
            "source": source,
            "target": name,
            "capacity": 200.0,
            "passage": [{"kind": "opening", "floor": crest, "section": section}],
        },
        {"name": name, "source": f"Below {name} crest", "target": target, "capacity": 200.0},
    )


def least_level(junction, level):
    return {"name": f"{junction} level", "quantity": {"level": junction}, "min": level}


def case(hours, limits=(), **system):
    return {
        "system": system,
        "grid": list(range(hours + 1)),
        "prices": prices(hours),
        "limits": list(limits),
    }


def cascade(hours, distributed=False):
    """The bundled cascade: two lakes, five delayed reaches and a forebay."""
    data = json.loads((DATA / "cascade.json").read_text())
    data["grid"] = list(range(hours + 1))
    data["prices"] = prices(hours)
    inflows = {"Upper A": 9.0, "Upper B": 6.0}
    for reservoir in data["system"]["reservoirs"]:
        reservoir["inflow"] = inflows.get(reservoir["name"], 0.0)
    if distributed:
        for river in data["system"]["rivers"]:
            if "transport" not in river:
                continue
            delay = river["transport"]["delay"]
            # Uniform travel time with the same mean as the fixed delay.
            river["transport"] = {
                "kind": "distributed",
                "curves": [{"reference_flow": 0, "edges": [0, 2 * delay], "weights": [1]}],
            }
    return data


def small_forebay(hours, distributed=False):
    """Stress case: a 1,000 m³ forebay without a spillway, 22 s at full flow.

    Units can hardly start or stop, because the forebay must pass on every
    change at once. Water is worth little, so the lakes are emptied. This was
    the only synthetic benchmark before the cascade got a realistic forebay.
    """
    data = cascade(hours, distributed)
    system = data["system"]
    lakes = {r["name"]: r for r in system["reservoirs"]}
    lakes["Upper A"]["water_value"] = 0.005
    lakes["Upper B"]["water_value"] = 0.004
    forebay = lakes["Forebay"]
    forebay.update(storage={"min": 0.0, "max": 1000.0}, initial_storage=500.0)
    del forebay["water_value"]
    forebay["level"]["slope"] = 0.01
    system["tunnels"] = [t for t in system["tunnels"] if t["target"] != "Forebay spillway"]
    system["rivers"] = [r for r in system["rivers"] if r["name"] != "Forebay spillway"]
    for river in system["rivers"]:
        river["water_value"] = 0.002 if river["target"] == "Forebay" else 0.0
    return data


def joined_lakes(hours):
    """Two lakes joined by an open tunnel; the plant draws from the drier one."""
    value = water_value(200)
    return case(
        hours,
        reservoirs=[
            lake("West", 0.0, 4e6, 290.0, 300.0, 2.5e6, value, inflow=3.0),
            lake("East", 0.0, 8e6, 290.0, 300.0, 5e6, value, inflow=14.0),
        ],
        boundaries=[{"name": "Fjord", "head": 95.0}],
        tunnels=[tunnel("Link", "East", "West", 60.0, 0.004)],
        plants=[{"name": "Station", "source": "West", "target": "Fjord"}],
        units=[
            unit("Large", "Station", 25.0, 200.0, 200.0),
            unit("Small", "Station", 12.0, 200.0, 120.0),
        ],
    )


def shared_tunnel(hours):
    """One lake, one headrace tunnel and four units that share its friction."""
    return case(
        hours,
        reservoirs=[lake("Lake", 0.0, 12e6, 480.0, 500.0, 8e6, water_value(280), inflow=22.0)],
        boundaries=[{"name": "Fjord", "head": 205.0}],
        limits=[least_level("Surge chamber", 440.0)],
        # 16 m of friction at the full 80 m³/s.
        tunnels=[tunnel("Headrace", "Lake", "Surge chamber", 80.0, 0.0025)],
        plants=[{"name": "Station", "source": "Surge chamber", "target": "Fjord"}],
        units=[
            unit("G1", "Station", 25.0, 280.0, 250.0),
            unit("G2", "Station", 25.0, 280.0, 250.0),
            unit("G3", "Station", 18.0, 280.0, 180.0, 0.91),
            unit("G4", "Station", 12.0, 280.0, 120.0, 0.90),
        ],
    )


def river_lakes(hours):
    """Three lakes in series, each plant releasing into a delayed river."""

    def reach(name, source, target, delay, release, value):
        return {
            "name": name,
            "source": source,
            "target": target,
            "capacity": 60.0,
            "transport": {"kind": "fixed", "delay": delay},
            "water_value": value,
            "history": {"times": [-4.0, 0.0], "values": [release]},
        }

    middle, low = water_value(100, 60), water_value(60)
    # Crests lie below the highest level, so floods can leave.
    crests, floods = zip(
        spillway("Middle spillway", "Middle", "Bottom", 251.0, 20.0),
        spillway("Bottom spillway", "Bottom", "Sea", 101.0, 20.0),
    )
    return case(
        hours,
        reservoirs=[
            lake("Top", 0.0, 8e6, 440.0, 455.0, 5e6, water_value(140, 100, 60), inflow=10.0),
            lake("Middle", 0.0, 2e6, 245.0, 252.0, 1.2e6, middle, inflow=4.0),
            lake("Bottom", 0.0, 1e6, 98.0, 102.0, 0.6e6, low, inflow=3.0),
        ],
        boundaries=[
            {"name": "Top tail", "head": 305.0},
            {"name": "Middle tail", "head": 150.0},
            {"name": "Sea", "head": 40.0},
        ],
        plants=[
            {"name": "P1", "source": "Top", "target": "Top tail", "discharge_river": "Upper river"},
            {
                "name": "P2",
                "source": "Middle",
                "target": "Middle tail",
                "discharge_river": "Lower river",
            },
            {"name": "P3", "source": "Bottom", "target": "Sea"},
        ],
        units=[
            unit("U1", "P1", 25.0, 140.0, 120.0),
            unit("U2", "P2", 32.0, 100.0, 110.0),
            unit("U3a", "P3", 20.0, 60.0, 60.0),
            unit("U3b", "P3", 20.0, 60.0, 60.0),
        ],
        rivers=[
            reach("Upper river", "Outfall 1", "Middle", 0.75, 10.0, middle),
            reach("Lower river", "Outfall 2", "Bottom", 1.5, 14.0, low),
            *floods,
        ],
        tunnels=list(crests),
    )


def adjustable_gates(hours):
    """Two lakes at different levels feed one plant through adjustable gates."""
    gate = {"openings": [0.0, {"min": 0.1, "max": 1.0}]}
    value = water_value(215)
    return case(
        hours,
        reservoirs=[
            lake("High", 0.0, 6e6, 340.0, 355.0, 4e6, value, inflow=12.0),
            lake("Low", 0.0, 5e6, 332.0, 344.0, 3e6, value, inflow=9.0),
        ],
        boundaries=[{"name": "Fjord", "head": 125.0}],
        limits=[least_level("Fork", 300.0)],
        tunnels=[
            tunnel("High gate", "High", "Fork", 50.0, 0.008, **gate),
            tunnel("Low gate", "Low", "Fork", 50.0, 0.005, **gate),
        ],
        plants=[{"name": "Station", "source": "Fork", "target": "Fjord"}],
        units=[
            unit("G1", "Station", 25.0, 215.0, 200.0),
            unit("G2", "Station", 18.0, 215.0, 150.0),
        ],
    )


def mixed_valley(hours):
    """Pressure tunnels, a flow-dependent delayed river, and varying inflows."""

    def inflow_series(base, daily_amp, wave_amp, phase=0.0):
        values = [
            round(
                max(
                    0.5,
                    base
                    + daily_amp * math.sin((t - 6 + phase) * math.pi / 12)
                    + wave_amp * math.sin(t * math.pi / 48),
                ),
                3,
            )
            for t in range(hours)
        ]
        return {"times": list(range(hours)), "values": values}

    upper_value = water_value(190, 95)
    lower_value = water_value(95)
    crest, flood = spillway("Valley spillway", "Valley", "Sea", 154.0, 20.0)
    valley_river = {
        "name": "Valley river",
        "source": "Outfall",
        "target": "Valley",
        "capacity": 60.0,
        "transport": {
            "kind": "distributed",
            "curves": [
                {"reference_flow": 0.0, "edges": [0.0, 1.0, 2.5], "weights": [0.3, 0.7]},
                {"reference_flow": 60.0, "edges": [0.0, 0.5, 1.5], "weights": [0.6, 0.4]},
            ],
        },
        "water_value": lower_value,
        "history": {"times": [-3.0, 0.0], "values": [12.0]},
    }
    return case(
        hours,
        limits=[least_level("Surge chamber", 315.0)],
        reservoirs=[
            lake(
                "High",
                0.0,
                8e6,
                340.0,
                355.0,
                5e6,
                upper_value,
                inflow=inflow_series(10.0, 2.5, 4.0),
            ),
            lake(
                "Side",
                0.0,
                4e6,
                340.0,
                355.0,
                2.5e6,
                upper_value,
                inflow=inflow_series(5.0, 1.0, 2.0, phase=4.0),
            ),
            lake(
                "Valley",
                0.0,
                1.5e6,
                148.0,
                155.0,
                0.8e6,
                lower_value,
                inflow=inflow_series(4.0, 1.5, 2.5, phase=2.0),
            ),
        ],
        boundaries=[
            {"name": "Upper tail", "head": 160.0},
            {"name": "Sea", "head": 55.0},
        ],
        tunnels=[
            tunnel("Link", "Side", "High", 40.0, 0.005),
            tunnel("Headrace", "High", "Surge chamber", 55.0, 0.003),
            crest,
        ],
        plants=[
            {
                "name": "Upper station",
                "source": "Surge chamber",
                "target": "Upper tail",
                "discharge_river": "Valley river",
            },
            {"name": "Lower station", "source": "Valley", "target": "Sea"},
        ],
        units=[
            unit("U1", "Upper station", 22.0, 190.0, 180.0),
            unit("U2", "Upper station", 16.0, 190.0, 140.0, 0.91),
            unit("L1", "Lower station", 24.0, 95.0, 100.0),
            unit("L2", "Lower station", 16.0, 95.0, 80.0, 0.91),
        ],
        rivers=[valley_river, flood],
    )


def operating_case(name, hours):
    """Extend a short quarter-hour fixture without repeating its initial state."""
    data = json.loads((DATA / "operating" / f"{name}.json").read_text())
    data["grid"] = [step / 4 for step in range(4 * hours + 1)]
    data["prices"] = prices(hours)
    # Weekends are cheaper; the second week has a different price level.
    data["prices"]["values"] = [
        price - (16 if hour // 24 % 7 >= 5 else 0) + 4 * (hour // 168)
        for hour, price in enumerate(data["prices"]["values"])
    ]
    if name == "forked_headrace":
        data["limits"][0]["max"] = weekly_events(hours, [(0, 1), (18.25, 0), (22.75, 1)])
    else:
        upper, lower = data["system"]["reservoirs"]
        upper["inflow"] = weekly_events(hours, [(0, 4), (0.75, 26), (6.5, 7), (42, 4)])
        lower["inflow"] = weekly_events(hours, [(0, 2), (1.5, 3), (18.25, 2)])
    return data


def weekly_events(hours, events):
    changes = [
        (week + offset, value)
        for week in range(0, hours, 168)
        for offset, value in events
        if week + offset < hours
    ]
    times, values = zip(*changes)
    return {"times": list(times), "values": list(values)}


QUARTER_HOUR_CASES = {
    "forked-headrace": lambda hours: operating_case("forked_headrace", hours),
    "routed-cascade": lambda hours: operating_case("routed_cascade", hours),
}


CASES = {
    "fixed": cascade,
    "distributed": lambda hours: cascade(hours, True),
    "small-forebay": small_forebay,
    "small-forebay-distributed": lambda hours: small_forebay(hours, True),
    "joined-lakes": joined_lakes,
    "shared-tunnel": shared_tunnel,
    "river-lakes": river_lakes,
    "adjustable-gates": adjustable_gates,
    "mixed-valley": mixed_valley,
    **QUARTER_HOUR_CASES,
}
