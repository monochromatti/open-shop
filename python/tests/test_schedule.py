"""Reading, simulating and bounding schedules, and what errors say."""

import signal
import time
from datetime import datetime, timedelta

import pytest

import openshop as op
from examples import cascade, market
from examples import reservoir as example
from examples.cascade import c

valley = example.valley
lake, g1, station, sea = valley.lake, valley.g1, valley.station, valley.sea
spot = valley.spot


@pytest.fixture(scope="module")
def schedule() -> op.Schedule:
    return valley.solve(example.forecast, example.state, time_limit="10s")


def test_income_is_the_objective(schedule: op.Schedule) -> None:
    assert schedule.verified
    assert schedule.income.total == pytest.approx(schedule.objective)
    sold = [mw * price for mw, price in zip(schedule[station.power], schedule[spot], strict=True)]
    assert schedule.income.energy == pytest.approx(sum(sold))


def test_expressions_read_what_they_limit(schedule: op.Schedule) -> None:
    mean = station.power.mean(every="12h")
    power = schedule[station.power]
    assert list(schedule[mean]) == pytest.approx([sum(power[:12]) / 12, sum(power[12:]) / 12])
    # A start or stop may add the least power, 1 MW, to the ramp.
    rates = schedule[abs(station.power.rate())]
    assert max(rates) <= 12 + 1 + 1e-6
    # The first rate would need the power before the start.
    assert rates.times[0] == example.start + timedelta(hours=1)
    assert schedule.select(ramp=abs(station.power.rate()), power=station.power)["ramp"][0] is None
    end = schedule[lake.storage.at(schedule.end)][0]
    assert end == pytest.approx(3e6 + 3600 * (6.0 * 24 - sum(schedule[station.flow])), abs=1.0)
    head = schedule[lake.level - sea.level]
    assert list(head) == pytest.approx([level - 20 for level in schedule[lake.level]])


def test_a_trace_has_its_own_times(schedule: op.Schedule) -> None:
    power, level = schedule.trace(station.power), schedule.trace(lake.level)
    assert power.times[1:] == power.ends[:-1]
    assert level.times == level.ends
    assert (level.times[0], level.times[-1]) == (schedule.start, schedule.end)


def test_a_simulation_of_the_plan_earns_the_same(schedule: op.Schedule) -> None:
    again = valley.simulate(example.forecast, example.state, {g1.flow: schedule[g1.flow]})
    assert again.objective == pytest.approx(schedule.objective, rel=1e-6)


def test_a_simulation_may_break_limits() -> None:
    flow = [20.0 if price > 80 else 0.0 for price in example.forecast[spot]]
    result = valley.simulate(example.forecast, example.state, {g1.flow: flow})
    assert not result.verified  # Starting at full power exceeds 12 MW per hour.
    with pytest.raises(op.InputError, match=r"does not state g1\.flow"):
        valley.simulate(example.forecast, example.state, {})


def test_a_gap_comes_with_its_bound() -> None:
    result = valley.solve(example.forecast, example.state, gap=0.05, time_limit="20s")
    assert result.bound is not None
    assert result.bound.gap <= 0.05
    assert result.bound.upper >= result.objective - 1e-6


def test_a_study_adds_limits_to_a_problem(schedule: op.Schedule) -> None:
    stop = g1.running == 0
    outage = valley.with_limits(stop)
    result = outage.solve(example.forecast, example.state, start=schedule, time_limit="10s")
    assert sum(result[station.power]) == 0
    assert result.objective < schedule.objective
    assert result.limits[stop].cost == 0
    assert schedule.objective > 0


def test_inflow_has_a_value(schedule: op.Schedule) -> None:
    try:
        value = schedule.inflow_value(lake)
    except op.NoSolutionError as error:
        pytest.skip(f"this plan has no single price: {error}")
    assert len(value) == 24
    assert min(value) >= 0


def test_a_watercourse_names_its_inputs() -> None:
    assert valley.inputs == {spot, lake.inflow}


def test_a_forecast_must_be_complete() -> None:
    bare = op.Forecast([0.0, 1.0], {})
    with pytest.raises(op.InputError, match=r"does not give lake\.inflow, spot"):
        valley.solve(bare, example.state)
    with pytest.raises(op.InputError, match="does not give cap"):
        capped = valley.with_limits(station.power <= 0.9 * op.Input("cap"))
        capped.solve(example.forecast, example.state)


@pytest.mark.parametrize(
    ("times", "values", "message"),
    [
        ([0.0, 1.0], [1.0], "spot: 1 values for 2 times"),
        ([0.0, 1.0], [None, float("nan")], "spot: all values are missing"),
        ([0.0, 1.0], [1.0, None], r"spot: the value at 1\.0 is missing"),
        ([1.0, 0.0], 1.0, "must increase"),
        ([0.0], 1.0, "needs its `end`"),
        ([], 1.0, "at least one time"),
        ([0.0, 1.0], {datetime(2026, 1, 1): 1.0}, "counts time in hours"),
    ],
)
def test_a_forecast_says_what_is_wrong(times: list[float], values: op.Values, message: str) -> None:
    with pytest.raises(op.InputError, match=message):
        op.Forecast(times, {spot: values})


def test_scenarios_leave_the_forecast_alone() -> None:
    flat = example.forecast | {spot: 50.0}
    assert set(flat[spot]) == {50.0}
    assert max(example.forecast[spot]) == 90.0
    assert list(flat[(spot - 10) / 2]) == [20.0] * 24


def test_infeasible_limits_are_an_error() -> None:
    full = valley.with_limits(lake.storage.at(example.start + timedelta(hours=2)) >= 4e6)
    with pytest.raises((op.InfeasibleError, op.NoSolutionError)):
        full.solve(example.forecast, example.state, time_limit="5s")


def test_mistakes_that_only_run_time_can_find() -> None:
    with pytest.raises(TypeError, match="between"):
        bool(station.power <= 3)
    with pytest.raises(op.InputError, match=r"the state does not give lake\.storage"):
        valley.solve(example.forecast, op.State({}))
    with pytest.raises(op.InputError, match="is not a limit"):
        op.Watercourse([station], price=spot, limits=[station.power == g1.power])  # ty: ignore[invalid-argument-type]
    with pytest.raises(op.InputError, match="must both have a time zone"):
        naive = lake.storage.at(datetime(2026, 3, 2).astimezone()) >= 0
        valley.with_limits(naive).solve(example.forecast, example.state)


def test_a_limit_on_arrivals_needs_those_before_the_start() -> None:
    arriving = (c.left.arrival + c.right.arrival).mean(rolling="2h")
    limited = c.with_limits(arriving >= 1)
    with pytest.raises(op.InputError, match="earlier values"):
        limited.solve(cascade.forecast, cascade.state, time_limit="2s")
    past = cascade.state | {c.left.arrival: {-3.0: 9.0}, c.right.arrival: {-3.0: 6.0}}
    result = limited.solve(cascade.forecast, past, time_limit="2s")
    assert result.verified
    assert result.trace(c.left.arrival)[0] == pytest.approx(9.0, abs=0.5)


def test_a_state_takes_measurements(schedule: op.Schedule) -> None:
    noon = example.forecast.times[12]
    state = schedule.state_at(noon) | {lake.storage: 2.5e6}
    rolled = valley.solve(example.forecast, state, time_limit="2s")
    assert rolled.verified
    assert rolled[lake.storage][0] == pytest.approx(2.5e6)


def test_an_interrupt_reaches_python_at_once() -> None:
    week = op.Forecast(
        op.times(example.start, example.start + timedelta(days=7), every="1h"),
        {spot: list(example.forecast[spot]) * 7, lake.inflow: 6.0},
    )
    previous = signal.signal(signal.SIGALRM, signal.default_int_handler)
    began = time.monotonic()
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.5)
        with pytest.raises(KeyboardInterrupt):
            valley.solve(week, example.state, gap=1e-9, time_limit="6s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert time.monotonic() - began < 2.0


def test_validate_finds_what_solve_would_refuse() -> None:
    valley.validate(example.forecast, example.state)
    with pytest.raises(op.InputError, match=r"give lake\.inflow, spot; the state .* lake\.storage"):
        valley.validate(op.Forecast([0.0, 1.0], {}), {})
    with pytest.raises(op.InputError, match="storage"):  # Known only to the core.
        valley.validate(example.forecast, {lake.storage: 9e6})


@pytest.fixture(scope="module")
def sold() -> op.Schedule:
    return market.market.solve(market.forecast, market.state, time_limit="3s")


def test_units_hold_reserves_within_their_range(sold: op.Schedule) -> None:
    m, schedule = market.market, sold
    assert schedule.verified
    held = schedule[m.fcr.up]
    assert max(held) <= 6 + 1e-6
    each = [schedule[m.fcr.up.on(unit)] for unit in m.units]
    assert list(held) == pytest.approx([sum(pair) for pair in zip(*each, strict=True)])
    for unit, up in zip(m.units, each, strict=True):
        power = schedule[unit.power]
        assert all(p + r <= 25 + 1e-6 for p, r in zip(power, up, strict=True))
        assert all(r <= 1e-6 or p > 0 for p, r in zip(power, up, strict=True))
    assert schedule.income.reserves == pytest.approx(12 * sum(held))
    owed = schedule.limits[m.owed]
    assert owed.cost == pytest.approx(300 * -sum(owed.deviations))
    assert owed.cost == pytest.approx(schedule.income.reserve_shortfall)
    # The same decisions, reserves included, earn the same.
    plan = {
        **{unit.flow: schedule[unit.flow] for unit in m.units},
        **{m.fcr.up.on(unit): up for unit, up in zip(m.units, each, strict=True)},
    }
    again = m.simulate(market.forecast, market.state, plan)
    assert again.objective == pytest.approx(schedule.objective, rel=1e-4)


def test_water_is_valued_between_two_prices(sold: op.Schedule) -> None:
    m, schedule = market.market, sold
    price = sum(market.forecast[m.spot]) / 24
    assert 30 < price < 60
    high = (price - 30) / 30

    def value(storage: float) -> float:
        above = storage - 3e6
        low_price = min(24_000 + 0.007 * above, 24_000 + 0.004 * above)
        high_price = min(45_000 + 0.014 * above, 45_000 + 0.008 * above)
        return (1 - high) * low_price + high * high_price

    end = schedule[m.lake.storage.at(schedule.end)][0]
    assert schedule.income.reservoirs == pytest.approx(value(end) - value(3e6))
