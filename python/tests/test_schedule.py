"""Reading, simulating and bounding schedules, and what errors say."""

import signal
import time
from collections.abc import Callable
from datetime import datetime, timedelta

import polars as pl
import pytest

import openshop as op
from examples import cascade as c
from examples import reservoir as example

lake, g1, station, sea = example.lake, example.g1, example.station, example.sea


@pytest.fixture(scope="module")
def schedule() -> op.Schedule:
    return example.problem.solve(example.forecast, example.state, time_limit="10s")


def test_income_is_the_objective(schedule: op.Schedule) -> None:
    assert schedule.verified
    assert schedule.income.total == pytest.approx(schedule.objective)
    sold = (schedule[station.power] * example.forecast["price"]).sum()
    assert schedule.income.energy == pytest.approx(sold)


def test_expressions_read_what_they_limit(schedule: op.Schedule) -> None:
    mean = station.power.mean(every="12h")
    assert schedule[mean].to_list() == pytest.approx(
        [schedule[station.power][:12].mean(), schedule[station.power][12:].mean()]
    )
    # A start or stop may add the least power, 1 MW, to the ramp.
    rates = schedule[abs(station.power.rate())].drop_nulls().to_list()
    assert max(rates) <= 12 + 1 + 1e-6
    end = schedule[lake.storage.at(schedule.end)].item()
    assert end == pytest.approx(
        3e6 + 3600 * (6.0 * 24 - float(schedule[station.flow].sum())), abs=1.0
    )
    head = schedule[lake.level - sea.level]
    assert head.to_list() == pytest.approx((schedule[lake.level] - 20).to_list())
    assert schedule.trace(station.power).columns == ["start", "end", "value"]
    assert schedule.trace(lake.level).columns == ["time", "value"]


def test_a_simulation_of_the_plan_earns_the_same(schedule: op.Schedule) -> None:
    again = example.problem.simulate(example.forecast, example.state, {g1.flow: schedule[g1.flow]})
    assert again.objective == pytest.approx(schedule.objective, rel=1e-6)


def test_a_simulation_may_break_limits() -> None:
    flow = pl.when(pl.col("price") > 80).then(20.0).otherwise(0.0)
    result = example.problem.simulate(example.forecast, example.state, {g1.flow: flow})
    assert not result.verified  # Starting at full power exceeds 12 MW per hour.
    with pytest.raises(op.InputError, match=r"does not state G1\.flow"):
        example.problem.simulate(example.forecast, example.state, {})


def test_a_gap_comes_with_its_bound() -> None:
    result = example.problem.solve(example.forecast, example.state, gap=0.05, time_limit="20s")
    assert result.bound is not None
    assert result.bound.gap <= 0.05
    assert result.bound.upper >= result.objective - 1e-6


def test_a_study_adds_limits_to_a_problem(schedule: op.Schedule) -> None:
    stop = g1.running == 0
    outage = example.problem.with_limits(stop)
    result = outage.solve(example.forecast, example.state, start=schedule, time_limit="10s")
    assert result[station.power].sum() == 0
    assert result.objective < schedule.objective
    assert result.cost_of(stop) == 0
    assert schedule.objective > 0


def test_inflow_has_a_value(schedule: op.Schedule) -> None:
    try:
        value = schedule.inflow_value(lake)
    except op.NoSolutionError as error:
        pytest.skip(f"this plan has no single price: {error}")
    assert len(value) == 24
    assert min(value) >= 0


def test_problem_names_the_columns_it_reads() -> None:
    assert example.problem.columns == {"time", "price", "inflow"}


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda f: f.drop("price"), "price: no column price among time, inflow"),
        (lambda f: f.with_columns(inflow=None), "Lake: all values are missing"),
        (lambda f: f.rename({"time": "t"}), "a column named 'time'"),
        (lambda f: f.reverse(), "must increase"),
    ],
)
def test_errors_say_what_is_wrong(
    change: Callable[[pl.DataFrame], pl.DataFrame], message: str
) -> None:
    with pytest.raises(op.InputError, match=message):
        example.problem.solve(change(example.forecast), example.state)


def test_infeasible_limits_are_an_error() -> None:
    full = example.problem.with_limits(lake.storage.at(example.start + timedelta(hours=2)) >= 4e6)
    with pytest.raises((op.InfeasibleError, op.NoSolutionError)):
        full.solve(example.forecast, example.state, time_limit="5s")


def test_mistakes_that_only_run_time_can_find() -> None:
    with pytest.raises(TypeError, match="between"):
        bool(station.power <= 3)
    with pytest.raises(op.InputError, match=r"the state needs Lake\.storage"):
        example.problem.solve(example.forecast, op.State({}))
    with pytest.raises(op.InputError, match="must both have a time zone"):
        naive = lake.storage.at(datetime(2026, 3, 2).astimezone()) >= 0
        example.problem.with_limits(naive).solve(example.forecast, example.state)


def test_a_limit_on_arrivals_needs_those_before_the_start() -> None:
    arriving = (c.left.arrival + c.right.arrival).mean(rolling="2h")
    problem = c.problem.with_limits(arriving >= 1)
    with pytest.raises(op.InputError, match="earlier values"):
        problem.solve(c.forecast, c.state, time_limit="2s")
    past = c.state | {c.left.arrival: {-3.0: 9.0}, c.right.arrival: {-3.0: 6.0}}
    result = problem.solve(c.forecast, past, time_limit="2s")
    assert result.verified
    assert float(result.trace(c.left.arrival)["value"][0]) == pytest.approx(9.0, abs=0.5)


def test_a_state_takes_measurements(schedule: op.Schedule) -> None:
    noon = example.forecast["time"][12]
    state = schedule.state_at(noon) | {lake.storage: 2.5e6}
    later = example.forecast.filter(pl.col("time") >= noon)
    rolled = example.problem.solve(later, state, time_limit="2s")
    assert rolled.verified
    assert rolled[lake.storage][0] == pytest.approx(2.5e6)


def test_an_interrupt_reaches_python_at_once() -> None:
    start = example.forecast["time"][0]
    week = pl.concat([example.forecast.drop("time")] * 7).with_columns(
        time=pl.Series([start + timedelta(hours=k) for k in range(7 * 24)])
    )
    previous = signal.signal(signal.SIGALRM, signal.default_int_handler)
    began = time.monotonic()
    try:
        signal.setitimer(signal.ITIMER_REAL, 0.5)
        with pytest.raises(KeyboardInterrupt):
            example.problem.solve(week, example.state, gap=1e-9, time_limit="6s")
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert time.monotonic() - began < 2.0
