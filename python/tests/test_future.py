"""Forecasts, the probabilities between days, and what water is worth before them."""

from collections.abc import Mapping
from itertools import product
from statistics import NormalDist
from typing import Any

import pytest

import straum as op
from examples import uncertain_days

HOUR = 36_000.0
"""Release of one hour at full flow, m³."""

lake = op.Reservoir(storage=(0, 1e6), level={0: 100.0, 1e6: 100.001}, name="Lake")
upper = op.Reservoir(storage=(0, 1e6), level={0: 200.0, 1e6: 200.001}, name="Upper")
sea = op.Boundary(level=0.0, name="Sea")
unit = op.Turbine(flow=(0, 10), power=(0, 20), head=(99, 101), efficiency=0.9, name="Unit")
station = op.Plant(lake, sea, [unit], name="Station")
reach = op.River(upper, lake, capacity=10, name="Reach").delay("30m")
valley = op.Watercourse([station, reach])

SEASON = op.minimum(
    0.01 * lake.storage + 0.004 * upper.storage,
    1000 + 0.001 * lake.storage + 0.001 * upper.storage,
    transit={reach.storage: lake.storage},
)
TRANSIT = {reach.storage: lake.storage}
CERTAIN = op.Persistence.constant({"price": 0.0})
WHOLE = {"price": (0, 100)}


def hours_from(
    start: int, prices: list[float], income: op.TerminalValue = SEASON
) -> op.Case[float]:
    """Each interval of an hour is a day of these tests."""
    return (
        valley.case(start, start + len(prices), every="1h")
        .observe({lake.storage: HOUR, upper.storage: 2 * HOUR})
        .expect(
            {
                valley.price: prices,
                lake.inflow: 0,
                upper.inflow: 0,
                valley.future_income: income,
            }
        )
    )


def later(day: int, values: Mapping[str, list[float]]) -> op.Case[float]:
    return hours_from(day + 1, values["price"])


def test_certain_days_are_worth_what_one_plan_over_all_of_them_earns() -> None:
    whole = hours_from(0, [30.0, 90.0, 60.0]).solve(absolute_gap=0.05)
    outlook = op.Outlook(
        {"price": [op.Ensemble([[90.0]]), op.Ensemble([[60.0]])]}, CERTAIN, bands=WHOLE
    )
    steps = []
    volumes = [n * HOUR for n in range(4)]
    future = op.value_future(
        outlook,
        later,
        {lake.storage: volumes, upper.storage: volumes},
        transit=TRANSIT,
        absolute_gap=0.05,
        progress=lambda done, count: steps.append((done, count)),
    )
    assert sorted(steps) == [(n + 1, 32) for n in range(32)]
    assert future.largest_gap <= 0.05
    assert future.unknown_gaps == 0
    assert set(future.excess) == set(product(volumes, volumes))
    first = hours_from(0, [30.0], future.value).solve(absolute_gap=0.05)
    assert first.income.to_go == pytest.approx(whole.income.to_go, abs=1.0)
    assert first.bound is not None
    assert first.bound.absolute_gap is not None
    assert first.bound.absolute_gap <= 0.05


def test_a_day_without_a_schedule_is_named() -> None:
    outlook = op.Outlook({"price": [op.Ensemble([[90.0]])]}, CERTAIN, bands=WHOLE)

    def forced(day: int, values: Mapping[str, list[float]]) -> op.Case[float]:
        return later(day, values).limit(firm=station.power >= 5)

    both = {lake.storage: [0, HOUR], upper.storage: [0, HOUR]}
    with pytest.raises(op.InfeasibleError, match="day 0 in state 0, Lake at 0 m³"):
        op.value_future(outlook, forced, both, transit=TRANSIT)
    with pytest.raises(op.InputError, match="water of Reach"):
        op.value_future(outlook, later, both)
    with pytest.raises(op.InputError, match="depends on Upper too"):
        op.value_future(outlook, later, {lake.storage: [0, HOUR]})


def test_an_error_of_the_listener_reaches_the_caller() -> None:
    outlook = op.Outlook({"price": [op.Ensemble([[90.0]])]}, CERTAIN, bands=WHOLE)

    def stop(done: int, count: int) -> None:
        raise KeyboardInterrupt

    volumes = {lake.storage: [0, HOUR], upper.storage: [0, HOUR]}
    with pytest.raises(KeyboardInterrupt):
        op.value_future(outlook, later, volumes, transit=TRANSIT, progress=stop)


def test_percentiles_and_a_large_ensemble_give_the_same_outlook() -> None:
    # Uniform between 0 and 10 m³/s, with a course that rises over the day.
    levels = [10, 50, 90]
    percentiles = op.Percentiles({p: [p / 10 - 0.5 * p / 100, p / 10] for p in levels})
    ensemble = op.Ensemble([[0.095 * (n + 0.5), 0.1 * (n + 0.5)] for n in range(100)])
    persistence = op.Persistence.constant({"inflow": 0.8})
    bands = {"inflow": (0, 70, 90, 100)}
    first, second = (
        op.Outlook({"inflow": [forecast] * 3}, persistence, bands=bands)
        for forecast in (percentiles, ensemble)
    )
    assert first.transitions == second.transitions
    for state, expected in enumerate((3.5, 8.0, 9.5)):
        for outlook in (first, second):
            assert outlook.values(2, state)["inflow"][1] == pytest.approx(expected, abs=0.02)
    for day in range(3):
        assert first.probabilities(day) == pytest.approx([0.7, 0.2, 0.1])
    # A flood is followed by a flood more often than one day in ten.
    assert first.transitions[0][2][2] > 0.4


def test_an_archive_tells_persistence_and_errors() -> None:
    persistence = op.Persistence.from_archive(uncertain_days.world(300))
    price, inflow = persistence.names
    # The surprise of the first day lasts: 0.8 / sqrt(1 + 0.8²).
    known = uncertain_days.PRICE_DRIFT / (1 + uncertain_days.PRICE_DRIFT**2) ** 0.5
    assert persistence.next_day[0][0][0] == pytest.approx(known, abs=0.1)
    assert abs(persistence.same_day[0][0][1]) < 0.2
    for name in (price, inflow):
        assert len(persistence.reliability[name]) == uncertain_days.DAYS_AHEAD
        assert all(0.8 < day.spread < 1.2 for day in persistence.reliability[name])

    # Forecasts that are 5 too low have outcomes above their middle.
    normal = NormalDist(50, 10)
    low = op.Percentiles({p: [normal.inv_cdf(p / 100) - 5] for p in (10, 50, 90)})
    outcomes = [normal.inv_cdf((n + 0.5) / 40) for n in range(40)]
    mornings = [{"price": [(low, [outcome])]} for outcome in outcomes]
    (found,) = op.Persistence.from_archive(mornings).reliability["price"]
    assert found.error == pytest.approx(5, abs=0.1)
    assert found.standard_error == pytest.approx(10 / 40**0.5, rel=0.05)


def test_days_beyond_the_archive_and_other_mistakes_are_refused() -> None:
    forecast = op.Ensemble([[1.0], [2.0]])
    archive = [{"price": [(forecast, [y])]} for y in (0.0, 1.5, 3.0)]
    one_day = op.Persistence.from_archive(archive)
    op.Outlook({"price": [forecast]}, one_day, bands=WHOLE)
    with pytest.raises(op.InputError, match="fewer than 2 days"):
        op.Outlook({"price": [forecast] * 2}, one_day, bands=WHOLE)
    with pytest.raises(op.InputError, match="bands: expected price"):
        op.Outlook({"price": [forecast]}, one_day, bands={})
    with pytest.raises(op.InputError, match="from 0 to 100"):
        op.Outlook({"price": [forecast]}, one_day, bands={"price": (0, 50)})
    with pytest.raises(op.InputError, match="no mornings"):
        op.Persistence.from_archive([])
    with pytest.raises(op.InputError, match="not two of"):
        op.Persistence.constant({"price": 0.5}, {("price", "inflow"): 0.1})
    with pytest.raises(op.InputError, match="contradict"):
        op.Outlook(
            {"a": [forecast], "b": [forecast], "c": [forecast]},
            op.Persistence.constant(
                {"a": 0.0, "b": 0.0, "c": 0.0},
                {("a", "b"): 0.9, ("b", "c"): 0.9, ("a", "c"): -0.9},
            ),
            bands=dict.fromkeys("abc", (0, 50, 100)),
        )
    with pytest.raises(op.InputError, match="day 0: expected Ensemble"):
        op.Outlook({"price": [op.Percentiles({10: [1.0], 90: [2.0]})]}, one_day, bands=WHOLE)
    with pytest.raises(op.InputError, match="interval 1, percentile 10 is 2, above"):
        op.Percentiles({10: [0.0, 2.0], 90: [1.0, 1.0]})
    with pytest.raises(op.InputError, match="go from 0 to 100"):
        op.Percentiles({0.1: [1.0], 0.5: [2.0], 0.9: [3.0]})
    with pytest.raises(op.InputError, match="one length"):
        op.Ensemble([[1.0], [1.0, 2.0]])
    dated: Any = {0: 30.0, 12: 60.0}
    with pytest.raises(op.InputError, match="value for each interval"):
        op.Ensemble([dated])
    with pytest.raises(op.InputError, match="both orders"):
        op.Persistence.constant({"a": 0.5, "b": 0.5}, {("a", "b"): 0.1, ("b", "a"): 0.2})


def test_mistakes_are_found_before_any_schedule_is_solved() -> None:
    outlook = op.Outlook({"price": [op.Ensemble([[90.0]])] * 2}, CERTAIN, bands=WHOLE)
    solved = []

    def limited(day: int, values: Mapping[str, list[float]]) -> op.Case[float]:
        known = later(day, values).observe({lake.storage: 9e5})
        return known.limit(high=lake.storage <= HOUR) if day == 0 else known

    def value(top: float) -> op.FutureValue:
        return op.value_future(
            outlook,
            limited,
            {lake.storage: [0, top], upper.storage: [0, HOUR]},
            transit=TRANSIT,
            absolute_gap=1.0,
            progress=lambda done, count: solved.append(done),
        )

    # The observed level breaks the limit, but the samples replace it.
    value(HOUR)
    assert len(solved) == 8
    solved.clear()
    with pytest.raises(op.InputError, match="day 0 in state 0"):
        value(3 * HOUR)
    assert not solved
    wrong: Any = {lake: [0, HOUR]}
    with pytest.raises(op.InputError, match="sample storages"):
        op.value_future(outlook, later, wrong)


def test_cuts_over_two_lakes() -> None:
    def income(volumes: tuple[float, float]) -> float:
        a, b = volumes
        return min(0.02 * a + 0.01 * b, 1000 + 0.01 * b)

    grid = {v: income(v) for v in product((0.0, 5e4, 1e5), (0.0, 1e5))}
    found = op.cuts_from_incomes((lake.storage, upper.storage), grid)
    assert set(found.excess.values()) == {0.0}
    assert len(found.value.cuts) == 2


def test_the_example_states_valid_cases() -> None:
    persistence = op.Persistence.from_archive(uncertain_days.world(20))
    outlook = uncertain_days.outlook_from(0.5, 1.0, persistence)
    assert outlook.states == 9
    for state in range(outlook.states):
        uncertain_days.later_day(0, outlook.values(0, state)).validate()
