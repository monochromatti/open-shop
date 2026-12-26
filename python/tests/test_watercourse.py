"""A watercourse as a class: names, studies, and mistakes in its body."""

import pytest

import openshop as op
from examples.reservoir import Valley, forecast, state, valley


def names(course: op.Watercourse) -> list[str]:
    return [rule.label or "" for rule in course._rules]


def test_attributes_name_components_and_limits() -> None:
    assert Valley.lake.name == "lake"
    assert repr(valley.station.power) == "station.power"
    assert names(valley) == ["ramp", "firm"]
    assert repr(valley) == "Valley(lake, station; 2 limits)"


def test_a_subclass_is_a_study() -> None:
    class Outage(Valley):
        ramp = None
        firm = (Valley.station.power.mean(every="12h") >= 3).or_pay(80)
        outage = Valley.g1.running <= {forecast.times[0]: 0, forecast.times[6]: 1}

    study = Outage()
    assert names(study) == ["firm", "outage"]
    assert names(valley) == ["ramp", "firm"]
    schedule = study.solve(forecast, state, time_limit="3s")
    assert max(schedule[valley.station.power][:6]) == 0
    assert schedule.limits[Outage.firm].values[0] >= 3 - 1e-6


def test_limits_can_be_added_later() -> None:
    more = valley.with_limits(valley.lake.level >= 70, stopped=valley.g1.running == 0)
    assert names(more) == ["ramp", "firm", "", "stopped"]
    assert names(valley) == ["ramp", "firm"]


def test_a_class_can_take_arguments() -> None:
    class Ramped(Valley):
        def __init__(self, ramp: float) -> None:
            super().__init__(limits=[abs(self.station.power.rate()) <= ramp], price=2 * self.spot)

    slow = Ramped(3)
    assert len(slow._rules) == 3
    assert repr(slow.price) == "2 * spot"
    assert valley.price == valley.spot


def test_a_list_is_named_by_its_items() -> None:
    class Many(op.Watercourse):
        sea = op.Boundary(level=0.0)
        lakes = tuple(op.Reservoir(storage=(0, 1e6), level={0: 10, 1e6: 20}) for _ in range(3))
        streams = tuple(
            op.River(lake, op.Boundary(level=0.0, name=f"mouth {i}"), capacity=9)
            for i, lake in enumerate(lakes)
        )
        floors = tuple(lake.level >= 12 for lake in lakes)
        price = 40.0

    many = Many()
    assert [lake.name for lake in many.lakes] == ["lakes[0]", "lakes[1]", "lakes[2]"]
    assert names(many) == ["floors[0]", "floors[1]", "floors[2]"]


def test_mistakes_in_a_class_body() -> None:
    with pytest.raises(TypeError, match="firm is False, not a limit"):

        class Compared(Valley):
            firm = Valley.station.power == Valley.g1.power

    with pytest.raises(TypeError, match="solve hides a method"):

        class Hidden(Valley):
            solve = op.Input()

    class Idle(Valley):
        g2 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)

    with pytest.raises(op.InputError, match="g2: a machine must belong to a plant"):
        Idle()
    with pytest.raises(op.InputError, match="has no name"):
        op.Watercourse([op.Boundary(level=0.0)], price=3.0)
    with pytest.raises(op.InputError, match="needs a price"):
        op.Watercourse().validate(forecast, {})
