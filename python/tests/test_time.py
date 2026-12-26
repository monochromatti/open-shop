"""Calendar time, partial periods, and schedules that continue each other."""

import json
from datetime import datetime, timedelta
from itertools import pairwise
from typing import Any, cast
from zoneinfo import ZoneInfo

import pytest

import openshop as op
from openshop._clock import Clock

spot = op.Input("spot")
lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0}, name="Lake")
sea = op.Boundary(level=20.0, name="Sea")
g1 = op.Turbine(
    flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=50, name="G1"
)
station = op.Plant(lake, sea, [g1], name="Station")
bypass = op.River(lake, sea, capacity=10, delay="90m", name="Bypass")
state = op.State({lake.storage: 3e6})


def forecast(start: datetime, hours: int) -> op.Forecast:
    end = Clock(start).time(hours)
    assert isinstance(end, datetime)
    prices = [30.0 + 40.0 * (h % 12 in (4, 5, 6, 7)) for h in range(hours)]
    return op.Forecast(op.times(start, end, every="1h"), {spot: prices, lake.inflow: 6.0})


def valley(*limits: op.Rule) -> op.Watercourse:
    return op.Watercourse(
        [station, bypass], price=spot, limits=limits, terminal_value=0.01 * lake.storage
    )


def windows(limit: op.Rule, known: op.Forecast, state: op.State = state) -> list[Any]:
    limits = valley(limit)._case(known, state)[0]["limits"]
    return cast(list[Any], json.loads(json.dumps(limits)))


OSLO = ZoneInfo("Europe/Oslo")


def spring() -> op.Forecast:
    """Two days, the first of which has 23 hours."""
    return forecast(datetime(2026, 3, 29, tzinfo=OSLO), 47)


def test_a_day_follows_the_calendar_when_clocks_change() -> None:
    row = windows(station.power.total(every="1d") >= 180, spring())[0]
    assert row["window"] == {"periods": [0, 23, 47]}
    rates = {"times": [0, 23], "values": pytest.approx([180 / 23, 180 / 24])}
    assert row["min"] == rates
    moment = spring()._clock.hours(datetime(2026, 3, 29, 12, tzinfo=OSLO))
    assert moment == 11


def test_a_total_reads_back_in_its_own_unit() -> None:
    limit = station.power.total(every="1d") >= 180
    schedule = valley(limit).solve(spring(), state, time_limit="10s")
    seen = schedule.limits[limit].values
    assert list(seen) == pytest.approx(list(schedule[station.power.total(every="1d")]))
    assert min(seen) >= 180 - 1e-3
    assert seen.times[1] == datetime(2026, 3, 30, tzinfo=OSLO)


def test_partial_periods_are_never_ignored_silently() -> None:
    known = forecast(datetime(2026, 1, 1, 6), 24)
    with pytest.raises(op.InputError, match="begins in an unknown past"):
        windows(station.power.mean(every="1d") >= 5, known)
    clipped = windows(station.power.mean(every="1d", partial="clip") >= 5, known)[0]
    assert clipped["window"] == {"periods": [0, 18, 24]}
    # The mean that amounts to 240 MWh in a whole day holds for each part of it.
    clipped = windows(station.power.total(every="1d", partial="clip") >= 240, known)[0]
    assert clipped["min"] == 10
    dropped = windows(station.power.mean(every="12h", partial="drop") >= 5, known)[0]
    assert dropped["window"] == {"periods": [6, 18]}


def test_known_past_counts_in_a_period_that_has_begun() -> None:
    ahead = forecast(datetime(2026, 1, 1, 6), 18)
    known = op.State({lake.storage: 3e6, g1.power: {datetime(2026, 1, 1): 8.0}})
    row = windows(station.power.mean(every="1d") >= 5, ahead, known)[0]
    assert row["window"] == {"periods": [-6, 18]}


def test_measured_past_comes_with_its_times() -> None:
    start = datetime(2026, 1, 1, 6)
    past = [start - timedelta(hours=h) for h in (3, 2, 1)]
    known = op.State(
        {
            lake.storage: dict(zip(past, [2.9e6, 3.0e6, 3.1e6], strict=True)),
            bypass.flow: dict(zip(past, [4.0, 5.0, 5.0], strict=True)),
        }
    )
    system = cast(Any, valley()._case(forecast(start, 12), known)[0]["system"])
    assert system["reservoirs"][0]["initial_storage"] == 3.1e6
    assert system["rivers"][0]["history"] == {"times": (-3, -2, 0), "values": (4, 5)}


def test_a_schedule_continues_as_the_core_continues_it() -> None:
    """`state_at` must keep all that `SchedulingProblem::restart_case` keeps."""
    limits = [
        (station.power.mean(every="12h") >= 6).or_pay(80),
        abs(bypass.flow.rate()) <= 3,
        bypass.flow >= 2,
    ]
    start = datetime(2026, 1, 1)
    known = forecast(start, 24)
    plan = valley(*limits)
    first = plan.solve(known, state, time_limit="2s")
    noon = start + timedelta(hours=7)
    core = json.loads(first._solution.remaining_case(7.0))
    ours = json.loads(json.dumps(plan._case(known, first.state_at(noon))[0]))

    def shifted(history: dict[str, list[float]]) -> tuple[list[float], list[float]]:
        return [t - 7 for t in history["times"]], history["values"]

    for kind in ("reservoirs", "units", "rivers"):
        for a, b in zip(core["system"][kind], ours["system"][kind], strict=True):
            assert a["name"] == b["name"]
            if kind == "units":
                for name in ("on", "flow", "power"):
                    assert shifted(a["history"][name]) == _pair(b["history"][name])
            elif kind == "rivers":
                assert shifted(a["history"]) == _pair(b["history"])
            else:
                assert a["initial_storage"] == b["initial_storage"]
    assert core["previous_interval_hours"] == ours["previous_interval_hours"]
    periods = [limit["window"]["periods"] for limit in (core["limits"][0], ours["limits"][0])]
    assert [t - 7 for t in periods[0]] == periods[1] == [-7, 5, 17]


def _pair(history: dict[str, list[float]]) -> tuple[list[float], list[float]]:
    return history["times"], history["values"]


def test_rolling_horizon_carries_out_one_consistent_plan() -> None:
    """Each day is planned with a horizon that moves on. Water and income must add up."""
    start = datetime(2026, 1, 1)
    plan = valley((station.power.mean(every="12h") >= 6).or_pay(80), bypass.flow >= 2)
    known, previous = state, None
    storages = []
    for k in range(3):
        # Each new forecast begins at midnight, and the schedule at the time of the state.
        ahead = forecast(start, 36 + 12 * k)
        schedule = plan.solve(ahead, known, start=previous, time_limit="2s")
        assert schedule.verified
        now = start + timedelta(hours=12 * k)
        assert schedule.start == now
        out = 3600 * sum(schedule[station.flow + bypass.flow][:12])
        filled = schedule[lake.storage][12] - schedule[lake.storage][0]
        assert filled == pytest.approx(6.0 * 12 * 3600 - out, abs=1.0)
        storages.append((schedule[lake.storage][0], schedule[lake.storage][12]))
        known, previous = schedule.state_at(now + timedelta(hours=12)), schedule
    assert all(a[1] == pytest.approx(b[0], abs=1.0) for a, b in pairwise(storages))


def test_a_state_says_where_the_schedule_starts() -> None:
    start = datetime(2026, 1, 1)
    now = start + timedelta(hours=5, minutes=20)
    schedule = valley().solve(
        forecast(start, 12), op.State({lake.storage: 3e6}, time=now), time_limit="2s"
    )
    assert schedule.verified
    assert schedule.start == now
    # The interval that has begun is shortened, and prices keep their times.
    assert schedule[spot].times[:2] == (now, start + timedelta(hours=6))
    assert list(schedule[spot]) == [70.0, 70.0, 70.0, 30.0, 30.0, 30.0, 30.0]
    with pytest.raises(op.InputError, match="the state is from"):
        valley().solve(forecast(start, 5), op.State({lake.storage: 3e6}, time=now))


def test_calendar_periods() -> None:
    autumn = Clock(datetime(2026, 10, 25, tzinfo=OSLO))
    assert autumn.periods("1d", 0, 30) == [0, 25, 49]
    assert autumn.periods("12h", 0, 25) == [0, 13, 25]
    assert autumn.periods("1h", 0, 25) == list(range(26))
    wednesday = Clock(datetime(2026, 1, 7, 8))
    assert wednesday.periods("1w", 0, 1) == [-56, 112]
    with pytest.raises(op.InputError, match="divides the day"):
        wednesday.periods("5h", 0, 10)
    start = datetime(2026, 10, 24, 12, tzinfo=OSLO)
    days = op.times(start, start + timedelta(days=3), every="1d")
    assert [t.hour for t in days] == [12, 12, 12]
    assert len(op.times(autumn.origin or start, days[1] + timedelta(hours=12), every="1h")) == 25
    assert op.times(0.0, 1.0, every="15m") == (0.0, 0.25, 0.5, 0.75)
