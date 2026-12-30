"""Reading, simulating and bounding schedules, and what errors say."""

import signal
import time
from datetime import timedelta

import pytest

import straum as op
from examples import cascade, market
from examples import reservoir as example
from examples.cascade import c

valley, base = example.valley, example.base
lake, g1, station, sea = valley.lake, valley.g1, valley.station, valley.sea
spot = valley.price


@pytest.fixture(scope="module")
def schedule() -> op.Schedule:
    return base.solve()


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


def test_a_simulation_is_not_verified_if_only_finer_steps_break_a_limit() -> None:
    """One step drains the lake slightly faster than the finer ones that check it."""
    pond = op.Reservoir(storage=(0, 1e6), level={0: 10.0, 1e6: 20.0}, name="pond")
    pipe = op.Tunnel(pond, op.Boundary(level=0.0, name="outside"), capacity=80, name="pipe")
    outlet = op.Watercourse([pipe.passage(op.Loss(0.004))])
    case = (
        outlet.case(0, 1, every="1h")
        .observe({pond.storage: 5e5})
        .expect({outlet.price: 0.0, pond.inflow: 0.0, pond.water_value: 0.0})
    )
    left = case.simulate({})[pond.storage.at(1.0)][0]
    assert case.limit(drained=pond.storage.at(1.0) <= left + 200).simulate({}).verified
    assert not case.limit(drained=pond.storage.at(1.0) <= left + 50).simulate({}).verified


def test_a_gap_comes_with_its_bound() -> None:
    result = base.solve(gap=0.05)
    assert result.bound is not None
    assert result.bound.gap <= 0.05
    assert result.bound.upper >= result.objective - 1e-6


def test_a_study_adds_limits_to_a_problem(schedule: op.Schedule) -> None:
    outage = base.limit(stop=g1.running == 0).continue_from(schedule)
    result = outage.solve()
    assert sum(result[station.power]) == 0
    assert result.objective < schedule.objective
    assert result.limits["stop"].cost == 0
    assert schedule.objective > 0


def test_infeasible_limits_are_an_error() -> None:
    full = base.limit(full=lake.storage.at(example.start + timedelta(hours=2)) >= 4e6)
    with pytest.raises(op.InfeasibleError):
        full.solve()


def test_a_comparison_has_no_truth() -> None:
    with pytest.raises(TypeError, match="between"):
        bool(station.power <= 3)


def test_a_limit_on_arrivals_needs_those_before_the_start() -> None:
    arriving = (c.left.arrival + c.right.arrival).mean(rolling="2h")
    limited = cascade.case.limit(arriving=arriving >= 1)
    with pytest.raises(op.InputError, match="earlier values"):
        limited.solve()
    past = {c.left.arrival: {-3.0: 9.0}, c.right.arrival: {-3.0: 6.0}}
    result = limited.observe(past).solve()
    assert result.verified
    assert result.trace(c.left.arrival)[0] == pytest.approx(9.0, abs=0.5)


def test_validate_finds_what_solve_would_refuse() -> None:
    assert base.validate() is base
    with pytest.raises(op.InputError, match="storage"):  # Known only to the core.
        base.observe({lake.storage: 9e6}).validate()


@pytest.fixture(scope="module")
def sold() -> op.Schedule:
    return market.case.solve(gap=0.25)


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


def test_down_reserves_are_told_from_up(sold: op.Schedule) -> None:
    m = market.market
    held = (
        market.case.expect({m.fcr.up.price: 0.0, m.fcr.down.price: 20.0})
        .drop("owed", "offered")
        .limit(down=m.fcr.down <= 4, owed=(m.fcr.down >= 5).or_pay(1.0))
        .solve()
    )
    down = held[m.fcr.down]
    assert max(down) == pytest.approx(4, abs=1e-4)
    assert held.income.reserves == pytest.approx(20 * sum(down))
    missing = [5 - mw for mw in down]
    assert [-mw for mw in held.limits["owed"].deviations] == pytest.approx(missing, abs=1e-5)


UNEVEN = valley.case(
    example.start,
    example.start + timedelta(hours=4),
    every={example.start: "30m", example.start + timedelta(hours=2): "1h"},
)


def uneven() -> op.Case:
    return UNEVEN.observe({lake.level: 100.0, g1.running: 1, g1.flow: 10.0, g1.power: 6.0}).expect(
        {spot: 50.0, lake.inflow: 6.0, lake.water_value: 0.009}
    )


def test_rates_are_per_hour_whatever_the_steps() -> None:
    """Flow changes between the middles of intervals, and storage over each of them."""
    flows = [10.0, 12.0, 12.0, 9.0, 15.0, 10.0]
    hours = [0.5, 0.5, 0.5, 0.75, 1.0]
    rates = [(b - a) / h for a, b, h in zip(flows, flows[1:], hours, strict=False)]
    result = (
        uneven()
        .limit(
            ramp=station.flow.rate() <= 3,
            level=lake.level.rate() <= 0,
            water=lake.storage.rate().abs() <= 1,
        )
        .simulate({g1.flow: flows})
    )
    assert list(result[station.flow.rate()]) == pytest.approx([0.0, *rates])
    ramp = result.limits["ramp"]
    assert list(ramp.values) == pytest.approx([0.0, *rates])
    assert list(ramp.deviations) == pytest.approx([0.0, *(max(0.0, r - 3) for r in rates)])
    water = [3600 * (6.0 - q) for q in flows]
    assert list(result[lake.storage.rate()]) == pytest.approx(water)
    assert list(result.limits["water"].values) == pytest.approx(water)
    assert list(result.limits["level"].values) == pytest.approx([w * 60 / 3e6 for w in water])


def test_a_range_sees_what_lies_within_the_period() -> None:
    result = uneven().simulate({g1.flow: [20.0, 20.0, 0.0, 0.0, 0.0, 0.0]})
    level = result.trace(lake.level)
    assert result[lake.level.range(every="4h")][0] == pytest.approx(max(level) - min(level))
    assert min(level) < min(level[0], level[-1])


def test_a_simulation_says_what_it_breaks() -> None:
    """Emptying the lake is a result to look at, not an error."""
    empty = base.observe({lake.level: 65.0}).limit(high=lake.level >= 64).simulate({g1.flow: 20.0})
    assert not empty.verified
    found = {broken.name: broken for broken in empty.violations}
    assert found["lake.storage"].amount == pytest.approx(empty[lake.storage.at(empty.end)][0] - 1e6)
    assert found["lake.storage"].time == empty.end
    assert found["high"].amount < -4
    assert "firm" not in found  # It has a price.
    assert found["high"].unit == "m" and found["lake.storage"].unit == "m³"
    assert "below its limit" in repr(empty)
    assert empty.trace(lake.level)[-1] < 60  # The curve continues below its first point.
    assert "lake.level" in empty._repr_html_()
    assert base.solve().violations == ()


def test_violations_name_states_ramps_and_totals() -> None:
    broken = (
        uneven()
        .limit(
            stopped=g1.running == 0,
            ramp=station.power.rate().abs() <= 1,
            daily=g1.flow.total(every="4h") <= 6e4,
        )
        .simulate({g1.flow: [20.0, 20.0, 0.0, 0.0, 0.0, 0.0]})
    )
    found = {v.name: v for v in broken.violations}
    assert {"stopped", "ramp", "daily"} <= set(found)
    assert "is not kept" in str(found["stopped"])
    assert found["ramp"].unit == "MW per hour"
    daily = found["daily"]
    assert daily.unit == "m³"
    assert daily.amount == pytest.approx(broken.limits["daily"].deviations[0])


def test_a_failed_search_leaves_its_nearest_attempt() -> None:
    """The start keeps the unit running, which the least storage cannot supply."""
    start = base.solve()
    heard: list[op.SearchEvent] = []
    kept = base.limit(running=g1.running == 1, full=lake.storage >= 2.9e6, soon=g1.flow >= 15)
    with pytest.raises((op.InfeasibleError, op.NoSolutionError)) as caught:
        kept.solve(start=start, progress=heard.append)
    error = caught.value
    assert tuple(heard) == error.log
    assert error.nearest is not None and not error.nearest.verified
    assert error.nearest.violations
    assert error.nearest.violations[0].name in str(error)


def test_a_search_tells_its_progress() -> None:
    heard: list[op.SearchEvent] = []
    schedule = base.solve(progress=heard.append)
    assert tuple(heard) == schedule.log
    assert any(event.verified for event in heard)
    assert "dispatch" in str(heard[0])


def test_an_error_in_progress_ends_the_wait() -> None:
    def fail(_: op.SearchEvent) -> None:
        raise RuntimeError("stop")

    with pytest.raises(RuntimeError, match="stop"):
        base.solve(progress=fail, time_limit="2s")


def test_a_simulation_takes_back_what_a_schedule_says() -> None:
    below = op.River(lake, sea, capacity=30, name="below").delay("1h")
    known = (
        op.Watercourse([station, below])
        .case(0, 4, every="1h")
        .observe({lake.storage: 3e6})
        .expect({spot: 50.0, lake.inflow: 6.0, lake.water_value: 0.009, below.inflow: 2.0})
    )
    result = known.simulate({g1.flow: 0.0, below.flow: [4.0, 4.0, 6.0, 2.0]})
    assert list(result[below.flow]) == pytest.approx([4, 4, 6, 2])
    lost = result[lake.storage][0] - result[lake.storage.at(4.0)][0]
    assert lost == pytest.approx(3600 * (16 - 4 * 2 - 4 * 6))
    with pytest.raises(op.InputError, match="less than its natural inflow"):
        known.simulate({g1.flow: 0.0, below.flow: 1.0})
    with pytest.raises(op.InputError, match=r"below\.arrival|cannot be prescribed"):
        known.simulate({g1.flow: 0.0, below.flow: 4.0, below.arrival: 1.0})
    with pytest.raises(op.InputError, match=r"station\.flow cannot be prescribed"):
        known.simulate({g1.flow: 0.0, below.flow: 4.0, station.flow: 1.0})


def test_running_can_be_stated() -> None:
    """A unit that is stated to run without water breaks its least flow."""
    still = uneven().simulate({g1.flow: 0.0, g1.running: 1})
    assert set(still[g1.running]) == {1.0}
    assert not still.verified
    assert set(uneven().simulate({g1.flow: 0.0})[g1.running]) == {0.0}


def test_accuracy_is_that_of_the_core() -> None:
    with pytest.raises(op.InputError):
        base.solve(accuracy=op.Accuracy(level=-1.0))


def test_what_is_expected_can_be_traced(schedule: op.Schedule) -> None:
    assert list(schedule.trace(spot)) == list(schedule[spot])
    assert set(schedule.trace(sea.level)) == {20.0}
    with pytest.raises(op.InputError, match="is not a quantity, such as"):
        schedule["station.power"]  # ty: ignore[invalid-argument-type]
    with pytest.raises(op.InputError, match="read it by itself"):
        schedule.select(station.power, station.power.total(every="6h"))


def test_a_period_that_is_dropped_is_not_read(schedule: op.Schedule) -> None:
    noon = base.continue_from(schedule, at=example.start + timedelta(hours=6))
    rest = noon.simulate({g1.flow: schedule[g1.flow][6:]})
    assert len(rest[station.power.mean(every="12h")]) == 2
    assert len(rest[station.power.mean(every="12h", partial="drop")]) == 1


def test_an_interrupt_reaches_python_at_once() -> None:
    """The solver thread runs on until its time limit, beside the tests that follow."""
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
            week.solve(gap=1e-9, time_limit="1s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert time.monotonic() - began < 2.0


def test_a_verified_schedule_breaks_nothing() -> None:
    """A limit that observes nothing in the case is not judged as if it always held."""
    week = station.power.mean(every="1w", partial="drop") >= 20
    schedule = base.limit(week=week).solve()
    assert schedule.verified
    assert schedule.violations == ()
    passed = lake.storage.at(example.start + timedelta(hours=6)) <= 1.1e6
    noon = base.continue_from(schedule, at=example.start + timedelta(hours=12))
    later = noon.limit(passed=passed).solve()
    assert later.violations == ()


def test_a_gap_that_is_not_reached_is_reported() -> None:
    with pytest.raises(op.GapNotReachedError) as caught:
        market.case.solve(gap=1e-9, time_limit="3s")
    assert caught.value.gap is not None and 1e-9 < caught.value.gap < 1
    assert caught.value.upper_bound is not None and caught.value.upper_bound > 1000
    assert caught.value.schedule is not None and caught.value.schedule.verified


def test_a_finer_accuracy_is_accepted() -> None:
    assert base.solve(accuracy=op.Accuracy(level=1e-3)).verified


def test_only_decisions_are_simulated() -> None:
    mean = {g1.flow.mean(every="1d"): 10.0}
    with pytest.raises(op.InputError, match=r"g1\.flow"):
        base.simulate(mean)  # ty: ignore[invalid-argument-type]
