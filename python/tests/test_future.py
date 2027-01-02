"""Forecasts, the probabilities between days, and what water is worth before them."""

import math
import random
from collections.abc import Callable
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
price, inflow = valley.price, lake.inflow
CERTAIN = op.Persistence.constant({price: 0.0})
WHOLE = {price: (0, 100)}


def hours_from(start: int, hours: int = 1) -> op.Case[float]:
    """Each interval of an hour is a day of these tests."""
    return (
        valley.case(start, start + hours, every="1h")
        .observe({lake.storage: HOUR, upper.storage: 2 * HOUR})
        .expect({lake.inflow: 0, upper.inflow: 0, valley.future_income: SEASON})
    )


def certain(*prices: float) -> op.Outlook:
    return op.Outlook({price: [op.Ensemble([[p]]) for p in prices]}, CERTAIN, bands=WHOLE)


def test_solve_until_returns_a_schedule_and_the_requested_certificate() -> None:
    result = hours_from(0, 3).expect({price: [30.0, 90.0, 60.0]}).solve_until(absolute_gap=0.05)
    assert result.reason == "gap_reached"
    assert result.schedule is not None and result.schedule.verified
    bound = result.schedule.bound
    assert bound is not None and bound.absolute_gap is not None
    assert bound.absolute_gap <= 0.05


def test_certain_days_are_worth_what_one_plan_over_all_of_them_earns() -> None:
    whole = hours_from(0, 3).expect({price: [30.0, 90.0, 60.0]}).solve(absolute_gap=0.05)
    steps = []
    volumes = [n * HOUR for n in range(4)]
    future = op.value_future(
        certain(90.0, 60.0),
        [hours_from(1), hours_from(2)],
        {lake.storage: volumes, upper.storage: volumes},
        transit=TRANSIT,
        absolute_gap=0.05,
        progress=lambda done, count: steps.append((done, count)),
    )
    assert sorted(steps) == [(n + 1, 32) for n in range(32)]
    assert future.largest_gap <= 0.05
    assert future.unknown_gaps == 0
    today = hours_from(0).expect({price: 30.0, valley.future_income: future.tonight.value})
    first = today.solve(absolute_gap=0.05)
    assert first.income.to_go == pytest.approx(whole.income.to_go, abs=1.0)
    assert first.bound is not None
    assert first.bound.absolute_gap is not None
    assert first.bound.absolute_gap <= 0.05


def test_water_of_each_lake_and_river_keeps_its_name() -> None:
    # Nothing can be earned on these days, so water stays where it is worth most.
    season = 0.004 * lake.storage + 0.01 * upper.storage
    days = [hours_from(k).expect({valley.future_income: season}) for k in (1, 2)]
    # The order of the lakes does not matter.
    for lakes in ((lake, upper), (upper, lake)):
        grid = {part.storage: [0.0, HOUR] for part in lakes}
        found = op.value_future(certain(0.0, 0.0), days, grid, transit=TRANSIT, absolute_gap=0.01)
        worth = {lake: 0.004, upper: 0.01}
        for volumes in product([0.0, HOUR], repeat=2):
            income = sum(worth[part] * v for part, v in zip(lakes, volumes, strict=True))
            for day in found.incomes:
                assert day[0][volumes] == pytest.approx(income, abs=0.05)
        ((after_first,),) = found.later
        for value in (found.tonight, after_first):
            assert set(value.excess) == set(product([0.0, HOUR], repeat=2))
            (cut,) = value.value.cuts
            slopes = {part.name: slope for part, slope in cut.slopes}
            assert slopes == {
                "Lake": pytest.approx(0.004, abs=1e-5),
                "Upper": pytest.approx(0.01, abs=1e-5),
            }
            assert value.value.transit == ((reach.storage, lake.storage),)


def test_a_day_without_a_schedule_is_named() -> None:
    forced = hours_from(1).limit(firm=station.power >= 5)
    both = {lake.storage: [0, HOUR], upper.storage: [0, HOUR]}
    with pytest.raises(op.InfeasibleError, match="day 0 in state 0, Lake at 0 m³"):
        op.value_future(certain(90.0), [forced], both, transit=TRANSIT)


def test_an_error_of_the_listener_reaches_the_caller() -> None:
    def stop(done: int, count: int) -> None:
        raise KeyboardInterrupt

    volumes = {lake.storage: [0, HOUR], upper.storage: [0, HOUR]}
    with pytest.raises(KeyboardInterrupt):
        op.value_future(certain(90.0), [hours_from(1)], volumes, transit=TRANSIT, progress=stop)


def test_percentiles_and_a_large_ensemble_give_the_same_outlook() -> None:
    # Uniform between 0 and 10 m³/s, with a course that rises over the day.
    levels = [10, 50, 90]
    percentiles = op.Percentiles({p: [p / 10 - 0.5 * p / 100, p / 10] for p in levels})
    ensemble = op.Ensemble([[0.095 * (n + 0.5), 0.1 * (n + 0.5)] for n in range(100)])
    persistence = op.Persistence.constant({inflow: 0.8})
    bands = {inflow: (0, 70, 90, 100)}
    first, second = (
        op.Outlook({inflow: [forecast] * 3}, persistence, bands=bands)
        for forecast in (percentiles, ensemble)
    )
    assert first.transitions == second.transitions
    for state, expected in enumerate((3.5, 8.0, 9.5)):
        for outlook in (first, second):
            assert outlook.values(2, state)[inflow][1] == pytest.approx(expected, abs=0.02)
    for day in range(3):
        assert first.probabilities(day) == pytest.approx([0.7, 0.2, 0.1])
    # A flood is followed by a flood more often than one day in ten.
    assert first.transitions[0][2][2] > 0.4


def test_an_outlook_keeps_quantities_apart_in_any_order() -> None:
    # Inflows that rise together have their courses one after the other.
    together = (lake.inflow, upper.inflow)
    of_price = [op.Ensemble([[10.0], [20.0]])] * 2
    of_inflows = [op.Ensemble([[1.0, 2.0], [3.0, 4.0]])] * 2
    persistence = op.Persistence.constant({price: 0.5, together: 0.0}, {(together, price): 0.5})
    forward, backward = (
        op.Outlook(
            dict(forecasts), persistence, bands={together: (0, 50, 100), price: (0, 25, 50, 100)}
        )
        for forecasts in (
            [(price, of_price), (together, of_inflows)],
            [(together, of_inflows), (price, of_price)],
        )
    )
    assert forward.transitions == backward.transitions
    for state in range(6):
        assert forward.values(1, state) == backward.values(1, state)
    likely = {0.0: 0.0, 1.0: 0.0}
    for state, chance in enumerate(forward.probabilities(0)):
        values = forward.values(0, state)
        high = values[lake.inflow] == [3.0]
        assert values[upper.inflow] == [4.0 if high else 2.0]
        assert values[price] in ([10.0], [20.0])
        likely[float(high == (values[price] == [20.0]))] += chance
    # Two normal scores with the correlation 0.5 agree in two cases of three.
    assert likely[1.0] == pytest.approx(2 / 3, abs=1e-3)


def test_an_archive_tells_persistence_and_errors() -> None:
    persistence = op.Persistence.from_archive(uncertain_days.world(300))
    price_then, inflow_then = uncertain_days.valley.price, uncertain_days.pond.inflow
    chance = random.Random(3)
    outlook = op.Outlook(
        {
            price_then: [uncertain_days.price_forecast(0.0, k) for k in (1, 2)],
            inflow_then: [uncertain_days.inflow_forecast(0.0, k, chance) for k in (1, 2)],
        },
        persistence,
        bands={price_then: (0, 50, 100), inflow_then: (0, 50, 100)},
    )
    # The price is high in the last two states. Two normal scores are both high, if one is,
    # with a probability of 1/2 + asin(correlation) / π. The surprise of the first day lasts:
    # its correlation is 0.8 / sqrt(1 + 0.8²).
    known = uncertain_days.PRICE_DRIFT / (1 + uncertain_days.PRICE_DRIFT**2) ** 0.5
    first = outlook.probabilities(0)
    lasting = sum(first[s] * sum(outlook.transitions[0][s][2:]) for s in (2, 3)) / 0.5
    assert lasting == pytest.approx(0.5 + math.asin(known) / math.pi, abs=0.05)
    assert first[3] == pytest.approx(0.25, abs=0.03)
    for quantity in (price_then, inflow_then):
        assert len(persistence.reliability[quantity]) == uncertain_days.DAYS_AHEAD
        assert all(0.8 < day.spread < 1.2 for day in persistence.reliability[quantity])

    # Forecasts that are 5 too low have outcomes above their middle.
    normal = NormalDist(50, 10)
    low = op.Percentiles({p: [normal.inv_cdf(p / 100) - 5] for p in (10, 50, 90)})
    outcomes = [normal.inv_cdf((n + 0.5) / 40) for n in range(40)]
    mornings = [{price: [(low, [outcome])]} for outcome in outcomes]
    (found,) = op.Persistence.from_archive(mornings).reliability[price]
    assert found.error == pytest.approx(5, abs=0.1)
    assert found.standard_error == pytest.approx(10 / 40**0.5, rel=0.05)


FORECAST = op.Ensemble([[1.0], [2.0]])
ONE_DAY = op.Persistence.from_archive([{price: [(FORECAST, [y])]} for y in (0.0, 1.5, 3.0)])
DATED: Any = {0: 30.0, 12: 60.0}
NAMED: Any = {"price": 0.5}
LAKES: Any = {lake: [0, HOUR]}


def outlook(
    days: int = 1, forecast: op.Forecast = FORECAST, bands: tuple[float, ...] = (0, 100)
) -> op.Outlook:
    return op.Outlook({price: [forecast] * days}, ONE_DAY, bands={price: bands})


def future(days: list[op.Case[float]], volumes: Any, transit: Any = TRANSIT) -> op.FutureValue:
    return op.value_future(certain(90.0, 90.0), days, volumes, transit=transit)


BOTH = {lake.storage: [0, HOUR], upper.storage: [0, HOUR]}


@pytest.mark.parametrize(
    ("mistake", "message"),
    [
        (lambda: outlook(2), "fewer than 2 days"),
        (lambda: outlook(bands=(0, 50)), "from 0 to 100"),
        (lambda: outlook(forecast=op.Percentiles({10: [1.0], 90: [2.0]})), "expected Ensemble"),
        (lambda: op.Outlook({price: [FORECAST]}, ONE_DAY, bands={}), "bands: expected price"),
        (lambda: op.Outlook({inflow: [FORECAST]}, ONE_DAY, bands=WHOLE), "forecasts: expected"),
        (lambda: outlook().values(0, 1), "1 days with 1 states"),
        (lambda: op.Persistence.from_archive([]), "expected different quantities|no mornings"),
        (lambda: op.Persistence.constant(NAMED), "not expected from outside"),
        (lambda: op.Persistence.constant({price: 60}), "between -1 and 1"),
        (lambda: op.Persistence.constant({price: 0.5, (price, inflow): 0.5}), "in one place"),
        (lambda: op.Persistence.constant({price: 0.5}, {(price, inflow): 0.1}), "not two of"),
        (
            lambda: op.Persistence.constant(
                {price: 0.5, inflow: 0.5}, {(price, inflow): 0.1, (inflow, price): 0.2}
            ),
            "both orders",
        ),
        (lambda: op.Percentiles({10: [0.0, 2.0], 90: [1.0, 1.0]}), "percentile 10 is 2, above"),
        (lambda: op.Percentiles({0.1: [1.0], 0.5: [2.0], 0.9: [3.0]}), "go from 0 to 100"),
        (lambda: op.Ensemble([[1.0], [1.0, 2.0]]), "one length"),
        (lambda: op.Ensemble([DATED]), "value for each interval"),
        (lambda: future([hours_from(1), hours_from(2)], LAKES), "sample the storage"),
        (lambda: future([hours_from(1), hours_from(2)], {lake.storage: []}), "two volumes"),
        (lambda: future([hours_from(1)], BOTH), "each of 2 days"),
        (lambda: future([hours_from(1), hours_from(3)], BOTH), "day 0 ends at"),
        (lambda: future([hours_from(1), hours_from(2)], BOTH, None), "water of Reach with Lake"),
        (
            lambda: future([hours_from(1), hours_from(2)], {lake.storage: [0, HOUR]}),
            "depends on Upper too",
        ),
    ],
)
def test_mistakes_are_refused(mistake: Callable[[], object], message: str) -> None:
    with pytest.raises(op.InputError, match=message):
        mistake()


def test_volumes_outside_a_limit_are_found_before_any_schedule_is_solved() -> None:
    solved = []
    first = hours_from(1).limit(high=lake.storage <= HOUR).observe({lake.storage: 9e5})

    def value(top: float) -> op.FutureValue:
        return op.value_future(
            certain(90.0, 90.0),
            [first, hours_from(2)],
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
    for day, case in enumerate(uncertain_days.later_days()):
        case.expect(outlook.values(day, day)).validate()
