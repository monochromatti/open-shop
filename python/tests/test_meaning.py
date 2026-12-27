"""Expressions must state exactly what the user guide of the core says in JSON."""

import json
import math
from collections.abc import Iterable
from pathlib import Path
from typing import Any, cast

import pytest

import openshop as op
from openshop._json import Json
from openshop.quantities import TerminalValue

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


def case(*components: op.Component) -> op.Case:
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


def valued(value: TerminalValue, *, upper_value: float) -> op.Case:
    """The case with a joint value for the lake below."""
    valley = op.Watercourse(COMPONENTS)
    return (
        valley.case(0, 48, every="6h")
        .observe({lake.storage: 3e6, upper.storage: 3e6})
        .expect({valley.price: 50.0, lake.inflow: 0.0, upper.inflow: 0.0})
        .expect({valley.future_income: value, upper.water_value: upper_value})
    )


def lowered(stated: op.Case) -> dict[str, Any]:
    return cast(dict[str, Any], json.loads(json.dumps(stated._lowered()[0])))


def stated(limit: op.Rule | Iterable[op.Rule]) -> dict[str, Json]:
    row = lowered(case().limit(it=limit))["limits"][0]
    return {k: v for k, v in row.items() if k != "name"}


FLOW: dict[str, Json] = {"arriving": [], "inflow": 0.0}
STATION: Json = {"power": ["Station"]}

CASES: list[tuple[op.Rule, dict[str, Json]]] = [
    # The limits of "Limits" in docs/guide.md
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
        bypass.flow >= least,
        {
            "quantity": {"flow": {"through": ["Bypass"], **FLOW}},
            "min": {"times": [0, 12], "values": [4, 6]},
        },
    ),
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
            "min": {"times": [0, 12], "values": [-4, -6]},
            "max": {"times": [0, 12], "values": [4, 6]},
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
    """The example of "Coupled terminal water values" in docs/guide.md."""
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
    """The example of "Spinning reserve capacity" in docs/guide.md, with a price for what lacks."""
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
