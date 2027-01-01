"""Expressions must state exactly what the user guide of the core says in JSON."""

import json
import math
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pytest

import straum as op
from straum._json import Json
from straum.quantities import TerminalValue

from .helpers import lowered

lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0}, name="Lake")
upper = op.Reservoir(storage=(1e6, 4e6), level={1e6: 160.0, 4e6: 220.0}, name="Upper")
fjord = op.Boundary(level=20.0, name="Fjord")
bypass = op.River(lake, fjord, capacity=30, name="Bypass").minimum_flow(1.0)
below = op.RiverJunction(name="Below the dam")
brook = op.River(below, fjord, capacity=30, name="Brook").delay("2h")
g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="G1")
g2 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="G2")
station = op.Plant(lake, fjord, [g1, g2], name="Station")
gate, side = (
    op.Tunnel(upper, lake, capacity=20, name=name)
    .passage(op.Loss(0.05, gate=True))
    .gate(op.Gate(openings))
    for name, openings in (("Gate", [0, (0.2, 1)]), ("Side", [0, 1]))
)

COMPONENTS: list[op.Component] = [station, bypass, brook, gate, side]
least = {0.0: 4.0, 12.0: 6.0}


def case(*components: op.Component) -> op.Case[float]:
    valley = op.Watercourse([*COMPONENTS, *components])
    return (
        valley.case(0, 48, every="6h")
        .observe({lake.storage: 3e6, upper.storage: 3e6})
        .expect(
            {
                valley.price: 50.0,
                lake.inflow: 0.0,
                upper.inflow: 0.0,
                lake.water_value: 0.0,
                upper.water_value: 0.0,
                brook.inflow: least,
            }
        )
    )


def valued(value: TerminalValue, *, upper_value: float) -> op.Case[float]:
    """The case with a joint value for the lake below."""
    valley = op.Watercourse(COMPONENTS)
    return (
        valley.case(0, 48, every="6h")
        .observe({lake.storage: 3e6, upper.storage: 3e6})
        .expect({valley.price: 50.0, lake.inflow: 0.0, upper.inflow: 0.0})
        .expect({valley.future_income: value, upper.water_value: upper_value})
    )


def stated(limit: op.Rule | Iterable[op.Rule]) -> dict[str, Json]:
    row = lowered(case().limit(it=limit))["limits"][0]
    return {k: v for k, v in row.items() if k != "name"}


FLOW: dict[str, Json] = {"arriving": [], "inflow": 0.0}
STATION: Json = {"power": ["Station"]}

CASES: list[tuple[op.Rule, dict[str, Json]]] = [
    # The limits of "Limits" in docs/watercourse.md
    (
        bypass.flow >= {0.0: 4.0, 12.0: 6.0},
        {
            "quantity": {"flow": {"through": ["Bypass"], **FLOW}},
            "min": {"times": [0, 12], "values": [4, 6]},
        },
    ),
    (
        station.power.rate().abs() <= 20,
        {"quantity": STATION, "measure": "rate", "min": -20, "max": 20},
    ),
    (
        (station.power.mean(between=(0.0, 24.0)) >= 50).or_pay(80),
        {"quantity": STATION, "window": {"periods": [0, 24]}, "min": {"value": 50, "price": 80}},
    ),
    (
        (lake.storage.at(24.0) >= 3e6).or_pay(0.02, up_to=2e4),
        {
            "quantity": {"storage": "Lake"},
            "window": {"at": 24},
            "min": {"value": 3e6, "price": 0.02, "allowance": 2e4},
        },
    ),
    (
        lake.level.range(every="1d") <= 0.5,
        {
            "quantity": {"level": "Lake"},
            "measure": "range",
            "window": {"periods": [0, 24, 48]},
            "max": 0.5,
        },
    ),
    (
        g1.running <= {0.0: 0, 6.0: 1},
        {"quantity": {"running": "G1"}, "max": {"times": [0, 6], "values": [0, 1]}},
    ),
    # A plan, conditions, costs and gates
    (
        g1.running == {0.0: 1, 6.0: 0},
        {
            "quantity": {"running": "G1"},
            "min": {"times": [0, 6], "values": [1, 0]},
            "max": {"times": [0, 6], "values": [1, 0]},
        },
    ),
    (
        (lake.level - fjord.level >= 118).when(g1.running),
        {
            "quantity": {"head": {"from": "Lake", "to": "Fjord"}},
            "min": 118,
            "when": {"running": "G1"},
        },
    ),
    (
        (lake.level - fjord.level >= 120).when(g1.starting),
        {
            "quantity": {"head": {"from": "Lake", "to": "Fjord"}},
            "min": 120,
            "when": {"starting": "G1"},
        },
    ),
    (
        bypass.flow.costs(0.002),
        {
            "quantity": {"flow": {"through": ["Bypass"], **FLOW}},
            "max": {"value": 0, "price": 0.002},
        },
    ),
    (
        (bypass.flow.change() == 0).or_pay(7),
        {
            "quantity": {"flow": {"through": ["Bypass"], **FLOW}},
            "measure": "change",
            "min": {"value": 0, "price": 7},
            "max": {"value": 0, "price": 7},
        },
    ),
    (
        op.sum(t.is_open for t in (gate, side)) <= 1,
        {"quantity": {"open_gates": ["Gate", "Side"]}, "max": 1},
    ),
    (gate.opening == 0.6, {"quantity": {"opening": "Gate"}, "min": 0.6, "max": 0.6}),
    # A gauge below several outlets, a rolling mean, and amounts
    (
        station.flow + brook.arrival + 3.0 >= 5,
        {
            "quantity": {"flow": {"through": ["Station"], "arriving": ["Brook"], "inflow": 3}},
            "min": 5,
        },
    ),
    (
        bypass.flow.mean(rolling="6h") >= 2,
        {"quantity": {"flow": {"through": ["Bypass"], **FLOW}}, "window": {"rolling": 6}, "min": 2},
    ),
    (
        bypass.flow.total(every="1d") <= 86400,
        {
            "quantity": {"flow": {"through": ["Bypass"], **FLOW}},
            "window": {"periods": [0, 24, 48]},
            "max": 1,
        },
    ),
    (
        (station.power.total(every="1d") >= 1200).or_pay(80, up_to=240),
        {
            "quantity": STATION,
            "window": {"periods": [0, 24, 48]},
            "min": {"value": 50, "price": 80, "allowance": 10},
        },
    ),
    (station.power.always() <= 40, {"quantity": STATION, "window": "always", "max": 40}),
    # Known data
    (
        bypass.flow >= [4, 4, 6, 6, 6, 6, 6, 6],
        {
            "quantity": {"flow": {"through": ["Bypass"], **FLOW}},
            "min": {"times": [0, 12], "values": [4, 6]},
        },
    ),
    # What a case expects may be a limit, and infinity lifts one.
    (
        bypass.flow >= lake.inflow,
        {"quantity": {"flow": {"through": ["Bypass"], **FLOW}}, "min": 0},
    ),
    (
        g1.running <= {0.0: 0, 6.0: math.inf},
        {"quantity": {"running": "G1"}, "max": {"times": [0, 6], "values": [0, None]}},
    ),
    (
        bypass.flow.rate().abs() <= least,
        {
            "quantity": {"flow": {"through": ["Bypass"], **FLOW}},
            "measure": "rate",
            # The first value also limits the change from before the start.
            "min": {"times": [-8760, 12], "values": [-4, -6]},
            "max": {"times": [-8760, 12], "values": [4, 6]},
        },
    ),
    (
        bypass.flow + brook.inflow >= 5,
        {
            "quantity": {
                "flow": {
                    "through": ["Bypass"],
                    "arriving": [],
                    "inflow": {"times": [0, 12], "values": [4, 6]},
                }
            },
            "min": 5,
        },
    ),
    (50 >= station.power, {"quantity": STATION, "max": 50}),
]


@pytest.mark.parametrize(("limit", "expected"), CASES, ids=lambda x: repr(x)[:60])
def test_expression_states_the_limit(limit: op.Rule, expected: dict[str, Json]) -> None:
    assert stated(limit) == {"measure": "value", **expected}


def test_an_infinite_constant_is_no_bound() -> None:
    row = stated(station.power <= math.inf)
    assert row == {"measure": "value", "quantity": STATION}


def test_rules_between_objects() -> None:
    rules = [
        op.at_most_one(g1, [g2]),
        op.wait_after_closing([gate], plants=[station], wait="3h"),
    ]
    system = lowered(case().limit(rules=rules))["system"]
    assert system["commitment_exclusions"] == [{"name": "rules[0]", "groups": [["G1"], ["G2"]]}]
    assert system["closure_waits"] == [{"tunnels": ["Gate"], "plants": ["Station"], "hours": 3.0}]


def test_cut_table_states_marginal_values() -> None:
    """The example of "Terminal water values" in docs/watercourse.md."""
    above = lake.storage - 482_000
    value = op.minimum(10_000 + 0.04 * above, 10_000 + 0.01 * above)
    stated = lowered(valued(value, upper_value=0.02))
    assert stated["terminal_values"] == [
        {
            "name": "future income 1",
            "slices": [
                {
                    "cuts": [
                        {
                            "rhs": pytest.approx(10_000 - 0.04 * 482_000),
                            "storage": {"Lake": {"reference_mm3": 0.0, "value_per_mm3": 40_000}},
                            "inflow_per_mm3": {},
                        },
                        {
                            "rhs": pytest.approx(10_000 - 0.01 * 482_000),
                            "storage": {"Lake": {"reference_mm3": 0.0, "value_per_mm3": 10_000}},
                            "inflow_per_mm3": {},
                        },
                    ]
                }
            ],
        }
    ]
    found = {r["name"]: r.get("water_value") for r in stated["system"]["reservoirs"]}
    assert found == {
        "Lake": None,
        "Upper": 0.02,
    }


def test_sampled_incomes_become_cuts() -> None:
    # The slope rises after 2 hm³, so the line from 1 to 4 hm³ passes 5,000 above.
    found = op.cuts_from_incomes(lake.storage, {4e6: 70e3, 1e6: 40e3, 2e6: 45e3})
    assert found.excess == {1e6: 0.0, 2e6: pytest.approx(5e3), 4e6: 0.0}
    (group,) = lowered(valued(found.value, upper_value=0.0))["terminal_values"]
    (cut,) = group["slices"][0]["cuts"]
    assert cut["rhs"] == pytest.approx(30e3)
    assert cut["storage"]["Lake"]["value_per_mm3"] == pytest.approx(10e3)
    with pytest.raises(op.InputError, match="at least two volumes"):
        op.cuts_from_incomes(lake.storage, {1e6: 40e3})


def test_a_constant_is_part_of_the_income_to_go() -> None:
    stated = lowered(valued(500.0 + 0.03 * lake.storage, upper_value=0.0))
    (group,) = stated["terminal_values"]
    assert group["slices"][0]["cuts"][0]["rhs"] == 500.0


def _plain(value: Any) -> Any:
    """Without order of objects, defaults of the core and rounding."""
    if isinstance(value, dict):
        kept = {k: _plain(v) for k, v in value.items()}
        defaults = {
            "allocation": 1.0,
            "electrical_efficiency": 1.0,
            "available": 1.0,
            "contraction": round(2 / 3, 12),
            "transport": {"kind": "fixed"},
        }
        return {
            k: v
            for k, v in sorted(kept.items())
            if v not in (0.0, None, [], {}) and defaults.get(k) != v
        }
    if isinstance(value, list):
        rows = [_plain(v) for v in value]
        named = all(isinstance(r, dict) and "name" in r for r in rows)
        return sorted(rows, key=lambda r: r["name"]) if named else rows
    return round(value, 12) if isinstance(value, float) else value


def _as_attributes(value: Any) -> Any:
    """`"Upper A"` is `upper_a` in a class."""
    if isinstance(value, dict):
        return {k: _as_attributes(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_as_attributes(v) for v in value]
    return value.lower().replace(" ", "_") if isinstance(value, str) else value


def test_a_reserve_states_its_market() -> None:
    """The reserve example in docs/watercourse.md, with a price for what lacks."""
    spinning = op.Reserve([g1], response="15m", name="Spinning")
    base = case(spinning).expect({spinning.up.price: 25.0, g1.reserve_available: {0: 1, 24: 0}})
    stated = lowered(
        base.limit(
            up=(spinning.up >= 3).or_pay(300),
            offered=spinning.up <= least,
            down=(spinning.down >= 2).or_pay(300),
        )
    )
    assert stated["limits"] == []
    units = {unit["name"]: unit for unit in stated["system"]["units"]}
    assert units["G1"]["reserve"]["available"] == {"times": [0, 24], "values": [1, 0]}
    assert stated["reserve_groups"] == [
        {
            "name": "Spinning",
            "units": ["G1"],
            "response_hours": 0.25,
            "activation_hours": 0.0,
            "up_price": 25.0,
            "down_price": 0.0,
            "up_requirement": 3.0,
            "down_requirement": 2.0,
            "up_max": {"times": [0, 12], "values": [4, 6]},
            "shortfall_cost": 300.0,
        }
    ]
    lifted = lowered(
        base.limit(
            up=(spinning.up >= [-math.inf] + [3.0] * 7).or_pay(300),
            offered=spinning.up <= [math.inf] + [2.0] * 7,
        )
    )["reserve_groups"][0]
    assert lifted["up_requirement"] == {"times": [0, 6], "values": [0, 3]}
    assert lifted["up_max"] == {"times": [0, 6], "values": [25, 2]}
    uneven = base.limit(up=(spinning.up >= 3).or_pay(300), down=spinning.down >= 2)
    with pytest.raises(op.InputError, match="costs the same up and down"):
        uneven.validate()


def test_water_values_by_price_and_inflow() -> None:
    wet = 0.001 * op.last_week(lake.inflow)
    value = op.by_price(
        {60.0: 5_000 + 0.03 * lake.storage, 20.0: op.minimum(0.01 * lake.storage + wet)},
        transit={brook.storage: lake.storage},
    )
    stated = lowered(valued(value, upper_value=0.0))

    def cut(rhs: float, slope: float, inflow: dict[str, float]) -> dict[str, object]:
        storage = {"Lake": {"reference_mm3": 0.0, "value_per_mm3": pytest.approx(slope)}}
        return {"rhs": rhs, "storage": storage, "inflow_per_mm3": inflow}

    assert stated["terminal_values"] == [
        {
            "name": "future income 1",
            "slices": [
                {"price": 20.0, "cuts": [cut(0.0, 10_000, {"Lake": 1000.0})]},
                {"price": 60.0, "cuts": [cut(5_000, 30_000, {})]},
            ],
            "transit_to": {"Brook": "Lake"},
        }
    ]


def test_cascade_is_the_case_of_the_rust_example() -> None:
    from examples import cascade

    path = Path(__file__).parents[2] / "examples/data/cascade.json"
    theirs = json.loads(path.read_text())
    assert _plain(lowered(cascade.case)) == _plain(_as_attributes(theirs))


def test_every_setting_reaches_the_core() -> None:
    """Each has its own value, so that none can take the place of another."""
    unit = (
        op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="Unit")
        .generator({1: 0.95, 25: 0.98})
        .minimum_efficiency(0.6)
        .penstock_loss(0.002)
        .reserve_energy(up=3, down=4)
        .start_cost(10)
        .stop_cost(20)
        .minimum_up("3h")
        .minimum_down("5h")
    )
    pump = op.Pump(
        flow=(5, 9),
        power=(1, 30),
        head=(90, 110),
        efficiency=op.PumpCurve({90.0: (9.0, 0.8), 110.0: (5.0, 0.7)}),
        name="Pump",
    ).motor(0.97)
    spread = op.Spread(["1h", "2h", "4h"], [0.75, 0.25])
    river = op.River(lake, fjord, capacity=30, name="Slow").delay({5.0: spread, 20.0: spread})
    channel = op.Tunnel(upper, lake, capacity=40, name="Channel").passage(
        [
            op.Channel({160.0: {0.0: 0.0, 2.0: 10.0}, 170.0: {0.0: 0.0, 1.0: 12.0}}, "upstream"),
            op.Reach(150.0, op.Section.rectangle(4, 3), op.Strickler(800, 40)),
            op.Rating({0.5: {150.0: 0.0, 160.0: 8.0}, 1.0: {150.0: 0.0, 160.0: 16.0}}),
            op.Sill(151.0),
        ]
    )
    weir = op.Tunnel(upper, lake, capacity=7, name="Weir").gate(op.Gate([0, 1], movement_cost=6))
    units = op.Plant(lake, fjord, [unit], name="Turbines").start_cost(30).outlet(op.Loss(0.001))
    pumps = op.Plant(lake, upper, [pump], name="Pumps")
    reserve = op.Reserve([unit], response="30s", name="Kept").activation("15m")
    system = case(river, channel, weir, units, pumps, reserve)
    core = lowered(system)

    def row(group: str, name: str) -> dict[str, Any]:
        return next(r for r in core["system"][group] if r["name"] == name)

    stated = row("units", "Unit")
    assert stated["electrical_efficiency"] == {"x": [1, 25], "y": [0.95, 0.98]}
    assert (stated["minimum_efficiency"], stated["loss_factor"]) == (0.6, 0.002)
    assert (stated["reserve"]["up_energy"], stated["reserve"]["down_energy"]) == (3, 4)
    assert stated["switching"] == {
        "startup_cost": 10,
        "shutdown_cost": 20,
        "minimum_up_time": 3,
        "minimum_down_time": 5,
    }
    lift = row("units", "Pump")
    assert (lift["mode"], lift["electrical_efficiency"]) == ("pump", 0.97)
    assert lift["pump_characteristic"] == {
        "heads": [90, 110],
        "discharge": [9, 5],
        "efficiency": [0.8, 0.7],
        "head_extrapolation": "error",
    }
    curves = [{"reference_flow": q, "edges": [1, 2, 4], "weights": [0.75, 0.25]} for q in (5, 20)]
    assert row("rivers", "Slow")["transport"] == {"kind": "distributed", "curves": curves}
    measured, reach, rating, sill = row("tunnels", "Channel")["passage"]
    assert measured == {
        "kind": "measured_loss",
        "reference": "upstream",
        "levels": [160, 170],
        "loss": [{"x": [0, 10], "y": [0, 2]}, {"x": [0, 12], "y": [0, 1]}],
    }
    assert reach["friction"] == {"strickler": {"length": 800, "coefficient": 40}}
    assert reach["section"] == {"width": {"x": [0, 3], "y": [4, 4]}, "open_top": False}
    assert rating["openings"] == [0.5, 1]
    assert [c["y"] for c in rating["discharge"]] == [[0, 8], [0, 16]]
    assert sill == {"kind": "sill", "level": 151}
    assert row("tunnels", "Weir")["gate"]["adjustment_cost"] == 6
    assert row("plants", "Turbines")["switching"]["startup_cost"] == 30
    assert row("plants", "Turbines")["outlet"] == [
        {"kind": "loss", "factor": 0.001, "movable": False}
    ]
    kept = core["reserve_groups"][0]
    assert (kept["response_hours"], kept["activation_hours"]) == (pytest.approx(30 / 3600), 0.25)


def test_the_opening_just_now_ends_the_past_of_a_gate() -> None:
    known = case()
    first = known.simulate(
        {q: 0.0 for q in (g1.flow, g2.flow, bypass.flow)} | {gate.opening: 0.0, side.opening: 0.0}
    )
    now = known.continue_from(first, at=6.0).observe({gate.opening: 0.5})
    tunnels = {t["name"]: t for t in lowered(now)["system"]["tunnels"]}
    history = tunnels["Gate"]["gate"]["history"]
    assert history["values"] == [0, 0.5]
    assert history["times"] == [0, pytest.approx(6 - 1 / 3600), 6]
