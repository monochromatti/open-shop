"""A watercourse as a class: names, settings, and mistakes in its body."""

from typing import Any

import pytest

import openshop as op
from examples.reservoir import Valley, valley

from .helpers import lowered


def test_attributes_name_components() -> None:
    assert Valley.lake.name == "lake"
    assert repr(valley.station.power) == "station.power"
    assert repr(valley) == "Valley(lake, station)"
    assert valley.parts(op.Turbine) == (valley.g1,)
    assert valley.parts(op.Reservoir) == (valley.lake,)


def test_a_setting_returns_a_changed_copy() -> None:
    plain = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="g")
    dear = plain.start_cost(100).minimum_up("4h").penstock_loss(0.002)

    def unit(turbine: op.Turbine) -> dict[str, Any]:
        station = op.Plant(valley.lake, valley.sea, [turbine], name="station")
        course = op.Watercourse([station])
        lake = valley.lake
        case = course.case(0, 2, every="1h").observe({lake.level: 100.0})
        case = case.expect({course.price: 50.0, lake.inflow: 0.0, lake.water_value: 0.0})
        return lowered(case)["system"]["units"][0]

    before, after = unit(plain), unit(dear)
    assert before["switching"] != after["switching"]
    assert after["switching"] == {
        "minimum_up_time": 4,
        "minimum_down_time": 0,
        "startup_cost": 100,
        "shutdown_cost": 0,
    }
    # Only the settings differ.
    changed = {key for key in after if before.get(key) != after[key]}
    assert len(changed) == 2


def test_a_setting_as_an_argument_is_explained() -> None:
    with pytest.raises(TypeError, match=r"write Turbine\(\.\.\.\)\.start_cost\(\.\.\.\)"):
        op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=9)  # ty: ignore[unknown-argument]
    with pytest.raises(TypeError, match="unexpected keyword argument 'colour'"):
        op.Boundary(level=0.0, colour="blue")  # ty: ignore[unknown-argument]


def test_a_list_is_named_by_its_items() -> None:
    class Many(op.Watercourse):
        sea = op.Boundary(level=0.0)
        lakes = tuple(op.Reservoir(storage=(0, 1e6), level={0: 10, 1e6: 20}) for _ in range(3))
        streams = tuple(
            op.River(lake, op.Boundary(level=0.0, name=f"mouth {i}"), capacity=9)
            for i, lake in enumerate(lakes)
        )

    assert [lake.name for lake in Many().lakes] == ["lakes[0]", "lakes[1]", "lakes[2]"]


def test_a_class_can_extend_another() -> None:
    class Wider(Valley):
        g2 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
        second = op.Plant(Valley.lake, Valley.sea, [g2])

    assert [plant.name for plant in Wider().parts(op.Plant)] == ["station", "second"]
    assert len(valley.parts(op.Plant)) == 1


def test_mistakes_in_a_class_body() -> None:
    with pytest.raises(TypeError, match=r"ramp is a limit: give it to a case, limit\(...\)"):

        class Limited(Valley):
            ramp = Valley.station.power <= 3

    with pytest.raises(TypeError, match="case hides what every watercourse has"):

        class Hidden(Valley):
            case = op.Boundary(level=0.0)

    class Idle(Valley):
        g2 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)

    with pytest.raises(op.InputError, match="g2: a machine must belong to a plant"):
        Idle()
    with pytest.raises(op.InputError, match="has no name"):
        op.Watercourse([op.Boundary(level=0.0)])


def test_parts_include_junctions() -> None:
    fork, bend = op.Junction(name="Fork"), op.RiverJunction(name="Bend")
    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0}, name="Lake")
    sea = op.Boundary(level=20.0, name="Sea")
    head, tail = (
        op.Tunnel(lake, fork, capacity=9, name="A"),
        op.Tunnel(fork, sea, capacity=9, name="B"),
    )
    above, below = (
        op.River(lake, bend, capacity=9, name="C"),
        op.River(bend, sea, capacity=9, name="D"),
    )
    valley = op.Watercourse([head, tail, above, below])
    assert valley.parts(op.Junction) == (fork,)
    assert valley.parts(op.RiverJunction) == (bend,)


def test_a_setting_must_exist() -> None:
    turbine = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
    with pytest.raises(AttributeError, match="Turbine has no setting strat_cost"):
        turbine._with(strat_cost=3)
