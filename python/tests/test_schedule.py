"""Reading, simulating and bounding schedules, and what errors say."""

import signal
import time
from datetime import timedelta

import pytest

import openshop as op
from examples import cascade, market
from examples import reservoir as example
from examples.cascade import c

valley, base = example.valley, example.base
lake, g1, station, sea = valley.lake, valley.g1, valley.station, valley.sea
spot = valley.price


@pytest.fixture(scope="module")
def schedule() -> op.Schedule:
    return base.solve(time_limit="10s")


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
    rates = schedule[station.power.rate().abs()]
    assert max(rates) <= 12 + 1 + 1e-6
    # The first rate would need the power before the start.
    assert rates.times[0] == example.start + timedelta(hours=1)
    assert schedule.select(ramp=station.power.rate().abs(), power=station.power)["ramp"][0] is None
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
    again = base.simulate({g1.flow: schedule[g1.flow]})
    assert again.objective == pytest.approx(schedule.objective, rel=1e-6)


def test_a_simulation_may_break_limits() -> None:
    flow = [20.0 if price > 80 else 0.0 for price in example.prices]
    result = base.simulate({g1.flow: flow})
    assert not result.verified  # Starting at full power exceeds 12 MW per hour.
    with pytest.raises(op.InputError, match=r"needs g1\.flow"):
        base.simulate({})


def test_a_gap_comes_with_its_bound() -> None:
    result = base.solve(gap=0.05, time_limit="20s")
    assert result.bound is not None
    assert result.bound.gap <= 0.05
    assert result.bound.upper >= result.objective - 1e-6


def test_a_study_adds_limits_to_a_problem(schedule: op.Schedule) -> None:
    outage = base.limit(stop=g1.running == 0).continue_from(schedule)
    result = outage.solve(time_limit="10s")
    assert sum(result[station.power]) == 0
    assert result.objective < schedule.objective
    assert result.limits["stop"].cost == 0
    assert schedule.objective > 0


def test_inflow_has_a_value(schedule: op.Schedule) -> None:
    try:
        value = schedule.inflow_value(lake)
    except op.NoSolutionError as error:
        pytest.skip(f"this plan has no single price: {error}")
    assert len(value) == 24
    assert min(value) >= 0


def test_infeasible_limits_are_an_error() -> None:
    full = base.limit(full=lake.storage.at(example.start + timedelta(hours=2)) >= 4e6)
    with pytest.raises((op.InfeasibleError, op.NoSolutionError)):
        full.solve(time_limit="5s")


def test_a_comparison_has_no_truth() -> None:
    with pytest.raises(TypeError, match="between"):
        bool(station.power <= 3)


def test_a_limit_on_arrivals_needs_those_before_the_start() -> None:
    arriving = (c.left.arrival + c.right.arrival).mean(rolling="2h")
    limited = cascade.case.limit(arriving=arriving >= 1)
    with pytest.raises(op.InputError, match="earlier values"):
        limited.solve(time_limit="2s")
    past = {c.left.arrival: {-3.0: 9.0}, c.right.arrival: {-3.0: 6.0}}
    result = limited.observe(past).solve(time_limit="2s")
    assert result.verified
    assert result.trace(c.left.arrival)[0] == pytest.approx(9.0, abs=0.5)


def test_an_interrupt_reaches_python_at_once() -> None:
    week = (
        valley.case(example.start, example.start + timedelta(days=7), every="1h")
        .observe({lake.level: 100.0})
        .expect({spot: example.prices * 7, lake.inflow: 6.0, lake.water_value: 0.009})
    )
    previous = signal.signal(signal.SIGALRM, signal.default_int_handler)
    began = time.monotonic()
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.5)
        with pytest.raises(KeyboardInterrupt):
            week.solve(gap=1e-9, time_limit="6s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert time.monotonic() - began < 2.0


def test_validate_finds_what_solve_would_refuse() -> None:
    assert base.validate() is base
    with pytest.raises(op.InputError, match="storage"):  # Known only to the core.
        base.observe({lake.storage: 9e6}).validate()


@pytest.fixture(scope="module")
def sold() -> op.Schedule:
    return market.case.solve(time_limit="3s")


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
    owed = schedule.limits["owed"]
    assert owed.cost == pytest.approx(300 * -sum(owed.deviations))
    assert owed.cost == pytest.approx(schedule.income.reserve_shortfall)
    # The same decisions, reserves included, earn the same.
    plan = {
        **{unit.flow: schedule[unit.flow] for unit in m.units},
        **{m.fcr.up.on(unit): up for unit, up in zip(m.units, each, strict=True)},
    }
    again = market.case.simulate(plan)
    assert again.objective == pytest.approx(schedule.objective, rel=1e-4)


def test_water_is_valued_between_two_prices(sold: op.Schedule) -> None:
    m, schedule = market.market, sold
    price = sum(schedule[m.price]) / 24
    assert 30 < price < 60
    high = (price - 30) / 30

    def value(storage: float) -> float:
        above = storage - 3e6
        low_price = min(24_000 + 0.007 * above, 24_000 + 0.004 * above)
        high_price = min(45_000 + 0.014 * above, 45_000 + 0.008 * above)
        return (1 - high) * low_price + high * high_price

    end = schedule[m.lake.storage.at(schedule.end)][0]
    assert schedule.income.reservoirs == pytest.approx(value(end) - value(3e6))
