"""Cases: what is said later replaces what was said, and mistakes are explained."""

import math
from datetime import timedelta
from itertools import pairwise

import pytest

import straum as op
from examples import cascade, market
from examples import reservoir as example

valley, base = example.valley, example.base
lake, g1, station, sea = valley.lake, valley.g1, valley.station, valley.sea


def test_a_step_leaves_the_case_before_it_alone() -> None:
    first = base.solve()
    dearer = base.expect({valley.price: [1.1 * price for price in example.prices]})
    second = dearer.solve()
    assert max(second[valley.price]) == pytest.approx(99.0)
    assert list(second[lake.inflow]) == [6.0] * 24  # Not said again, and so unchanged.
    assert second.objective > first.objective
    assert max(base.solve()[valley.price]) == 90.0


def test_limits_are_added_replaced_and_dropped_by_name() -> None:
    wider = base.limit(
        ramp=station.power.rate().abs() <= 20,
        available=[unit.running <= 1 for unit in valley.parts(op.Turbine)],
    )
    schedule = wider.solve()
    assert list(schedule.limits) == ["ramp", "firm", "available[g1]"]
    assert ".abs() <= 20" in repr(wider)
    assert ".abs() <= 12" in repr(base)
    fewer = repr(wider.drop("available", "ramp"))
    assert "firm" in fewer
    assert "ramp" not in fewer
    assert "available" not in fewer
    with pytest.raises(op.InputError, match="no limit is named rmp; did you mean ramp"):
        base.drop("rmp")
    with pytest.raises(KeyError, match="did you mean firm"):
        schedule.limits["frm"]


def test_several_limits_on_one_object_are_numbered() -> None:
    twice = base.limit(bounds=[station.power <= 20, station.power >= 0])
    assert "bounds[0]" in repr(twice)
    assert "bounds[1]" in repr(twice)


def test_infinity_lifts_a_limit() -> None:
    cap = [math.inf] * 12 + [10.0] * 12
    schedule = base.drop("firm").limit(cap=station.power <= cap).solve()
    assert max(schedule[station.power][:12]) > 10
    assert max(schedule[station.power][12:]) <= 10 + 1e-6
    with pytest.raises(op.InputError, match="cap: no value can be at least inf"):
        base.limit(cap=station.power >= math.inf).validate()
    with pytest.raises(op.InputError, match="price: only a limit can be infinite"):
        base.expect({valley.price: math.inf}).validate()


@pytest.mark.parametrize(
    "limit",
    [
        lake.storage <= math.inf,
        lake.level >= -math.inf,
        station.flow.total(every="1d") <= math.inf,
        station.power.total(every="1d") <= math.inf,
        station.power.rate().abs() <= math.inf,
        g1.running <= math.inf,
    ],
    ids=repr,
)
def test_an_infinite_limit_changes_nothing(limit: op.Rule) -> None:
    free = base.solve().objective
    assert base.limit(none=limit).solve().objective == pytest.approx(free)


def test_a_level_states_the_storage() -> None:
    schedule = base.observe({lake.level: 97.5}).solve()
    assert schedule[lake.storage][0] == pytest.approx(2.875e6)
    assert schedule[lake.level][0] == pytest.approx(97.5)
    upper = cascade.c.upper_a  # A polynomial, 500 m at 5 Mm³
    stored = cascade.case.observe({upper.level: 500.0}).solve()[upper.storage][0]
    assert stored == pytest.approx(5e6)
    with pytest.raises(op.InputError, match=r"lake.level: 300 m lies outside 60 to 120 m"):
        base.observe({lake.level: 300.0})
    with pytest.raises(op.InputError, match="either its level or its storage"):
        base.observe({lake.level: 100.0, lake.storage: 3e6})


def test_a_tide_changes_the_head() -> None:
    tide = [20.0] * 12 + [22.0] * 12
    schedule = base.expect({sea.level: tide}).solve()
    assert list(schedule[sea.level]) == tide
    # The head of an interval is the mean of the level, joined by lines between steps.
    level = schedule.trace(lake.level)
    steps = list(pairwise(zip(level.times, level, strict=True)))
    head = schedule[lake.level - sea.level]
    for a, b, h, low in zip(head.times, head.ends, head, tide, strict=True):
        area = sum((d - c).seconds * (u + v) / 2 for (c, u), (d, v) in steps if a <= c < d <= b)
        assert h == pytest.approx(area / (b - a).seconds - low)
    assert set(base.solve()[sea.level]) == {20.0}


def test_reserves_follow_their_price() -> None:
    fcr = market.market.fcr
    free = market.case.expect({fcr.up.price: 0.0}).drop("owed").solve()
    assert free.income.reserves == 0
    first, second = market.market.units
    alone = market.case.expect({first.reserve_available: 0}).solve(gap=0.25)
    assert max(alone[fcr.up.on(first)]) <= 1e-6
    assert max(alone[fcr.up.on(second)]) > 1


def test_water_has_exactly_one_value() -> None:
    bare = (
        valley.case(example.start, example.end, every="1h")
        .observe({lake.level: 100.0})
        .expect({valley.price: 50.0, lake.inflow: 6.0})
    )
    with pytest.raises(op.InputError, match=r"needs expect\(\{lake.water_value: ...\}\)"):
        bare.validate()
    income = {valley.future_income: op.minimum(0.009 * lake.storage)}
    bare.expect(income).validate()
    with pytest.raises(op.InputError, match="lake is valued twice"):
        base.expect(income).validate()
    with pytest.raises(op.InputError, match="only future_income can depend on storage"):
        base.expect({lake.water_value: 0.009 * lake.storage})
    # A single slope is the same as a water value. Each search stops at its gap,
    # so equal cases agree only to that.
    gap = 1e-5
    same = bare.expect({valley.future_income: 0.009 * lake.storage}).solve(gap=gap)
    value = bare.expect({lake.water_value: 0.009}).solve(gap=gap)
    for schedule in same, value:
        assert schedule.bound is not None
        assert schedule.bound.gap is not None
        assert schedule.bound.gap <= gap
    assert same.objective == pytest.approx(value.objective, rel=gap)


def test_income_to_go_counts_all_water_that_is_left() -> None:
    schedule = base.expect({lake.water_value: 0.009}).solve()
    income = schedule.income
    left = 0.009 * schedule[lake.storage.at(schedule.end)][0]
    assert income.remaining_water == pytest.approx(left)
    # `total` counts the change in the value of water, here all that differs.
    before = 0.009 * schedule[lake.storage][0]
    assert income.to_go == pytest.approx(schedule.objective + before)


def test_everything_that_is_missing_is_named_at_once() -> None:
    needs = (
        r"needs observe\(\{lake.level: ...\}\) and "
        r"expect\(\{price: ..., lake.inflow: ..., lake.water_value: ...\}\)"
    )
    with pytest.raises(op.InputError, match=needs):
        valley.case(0, 3, every="1h").solve()


@pytest.mark.parametrize(
    ("values", "message"),
    [
        ([1.0], "price: 1 values for 24 intervals"),
        ([1.0] * 23 + [None], "price: the value at 2026-03-02 23:00:00 is missing"),
        ([1.0] * 23 + [math.nan], "is missing: fill it, or, where nothing is limited"),
        ({0.0: 1.0}, "price: 0.0 is a number, but the case has dates"),
    ],
)
def test_wrong_values_are_named(values: op.Values, message: str) -> None:
    with pytest.raises(op.InputError, match=message):
        base.expect({valley.price: values}).validate()


def test_wrong_objects_are_named() -> None:
    other = op.Reservoir(storage=(0, 1), level={0: 0, 1: 1}, name="lak")
    with pytest.raises(op.InputError, match=r"cannot observe lak.level; did you mean lake"):
        base.observe({other.level: 0.5})
    with pytest.raises(op.InputError, match=r"cannot expect lak.inflow; did you mean lake.inflow"):
        base.expect({other.inflow: 0.5})
    with pytest.raises(op.InputError, match="wrong: False is not a limit"):
        base.limit(wrong=station.power == g1.power)  # ty: ignore[invalid-argument-type]
    with pytest.raises(op.InputError, match="must both have a time zone"):
        zoned = lake.storage.at(example.start.astimezone()) >= 0
        base.limit(zoned=zoned).validate()


def test_a_case_shows_itself() -> None:
    text = repr(base)
    for part in ("24 intervals", "lake.storage: 3e+06", "price: 30 to 90", "or pay 80"):
        assert part in text
    page = base._repr_html_()
    assert "<table>" in page
    assert "&gt;= 6" in page  # Names and signs cannot break the page.


def test_a_schedule_shows_itself() -> None:
    schedule = base.solve()
    page = schedule._repr_html_()
    for part in ("energy", "station.power", "lake.level", "price"):
        assert part in page


def test_a_case_can_continue_itself_before_anything_is_done() -> None:
    schedule = base.solve()
    again = base.continue_from(schedule).solve()
    assert again.start == example.start
    assert again.objective >= schedule.objective - 1e-3
    assert base.continue_from(schedule, at=example.noon).end == example.start + timedelta(days=1)
