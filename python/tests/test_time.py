"""Calendar time, partial periods, and schedules that continue each other."""

import json
from datetime import UTC, datetime, timedelta
from itertools import pairwise
from typing import Any, cast
from zoneinfo import ZoneInfo

import polars as pl
import pytest

import openshop as op
from openshop._data import Table

lake = op.Reservoir(
    "Lake", storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0}, inflow=pl.col("inflow")
)
sea = op.Boundary("Sea", level=20.0)
g1 = op.Turbine("G1", flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=50)
station = op.Plant("Station", lake, sea, [g1])
bypass = op.River("Bypass", lake, sea, capacity=10, delay="90m")
state = op.State({lake.storage: 3e6})


def forecast(start: datetime, hours: int) -> pl.DataFrame:
    times = pl.datetime_range(
        start, start + timedelta(hours=hours - 1), "1h", eager=True, time_zone=None
    )
    prices = [30.0 + 40.0 * (h % 12 in (4, 5, 6, 7)) for h in range(hours)]
    return pl.DataFrame({"time": times, "price": prices, "inflow": [6.0] * hours})


def problem(*limits: op.Rule) -> op.Problem:
    return op.Problem(
        [station, bypass], price=pl.col("price"), limits=limits, terminal_value=0.01 * lake.storage
    )


def windows(limit: op.Rule, table: pl.DataFrame, state: op.State = state) -> list[Any]:
    limits = problem(limit)._case(table, state, None)[1]["limits"]
    return cast(list[Any], json.loads(json.dumps(limits)))


OSLO = ZoneInfo("Europe/Oslo")


def spring() -> pl.DataFrame:
    """Two days, the first of which has 23 hours."""
    start = datetime(2026, 3, 28, 23, tzinfo=UTC)
    table = forecast(start.replace(tzinfo=None), 47)
    zoned = pl.col("time").dt.replace_time_zone("UTC").dt.convert_time_zone("Europe/Oslo")
    return table.with_columns(zoned)


def test_a_day_follows_the_calendar_when_clocks_change() -> None:
    row = windows(station.power.total(every="1d") >= 180, spring())[0]
    assert row["window"] == {"periods": [0, 23, 47]}
    rates = {"times": [0, 23], "values": pytest.approx([180 / 23, 180 / 24])}
    assert row["min"] == rates
    moment = Table.read(spring()).clock.hours(datetime(2026, 3, 29, 12, tzinfo=OSLO))
    assert moment == 11


def test_a_total_reads_back_in_its_own_unit() -> None:
    limit = station.power.total(every="1d") >= 180
    schedule = problem(limit).solve(spring(), state, time_limit="10s")
    assert schedule.limits["value"].to_list() == pytest.approx(
        schedule[station.power.total(every="1d")].to_list()
    )
    assert min(schedule.limits["value"]) >= 180 - 1e-3
    assert schedule.limits["start"].to_list()[1] == datetime(2026, 3, 30, tzinfo=OSLO)


def test_partial_periods_are_never_ignored_silently() -> None:
    table = forecast(datetime(2026, 1, 1, 6), 24)
    with pytest.raises(op.InputError, match="begins in an unknown past"):
        windows(station.power.mean(every="1d") >= 5, table)
    clipped = windows(station.power.mean(every="1d", partial="clip") >= 5, table)[0]
    assert clipped["window"] == {"periods": [0, 18, 24]}
    # The mean that amounts to 240 MWh in a whole day holds for each part of it.
    clipped = windows(station.power.total(every="1d", partial="clip") >= 240, table)[0]
    assert clipped["min"] == 10
    dropped = windows(station.power.mean(every="12h", partial="drop") >= 5, table)[0]
    assert dropped["window"] == {"periods": [6, 18]}


def test_known_past_counts_in_a_period_that_has_begun() -> None:
    table = forecast(datetime(2026, 1, 1, 6), 18)
    known = op.State({lake.storage: 3e6, g1.power: {datetime(2026, 1, 1): 8.0}})
    row = windows(station.power.mean(every="1d") >= 5, table, known)[0]
    assert row["window"] == {"periods": [-6, 18]}


def test_measured_past_is_read_like_a_forecast() -> None:
    start = datetime(2026, 1, 1, 6)
    past = pl.DataFrame(
        {
            "time": [start - timedelta(hours=h) for h in (3, 2, 1)],
            "lake": [2.9e6, 3.0e6, 3.1e6],
            "bypass": [4.0, 5.0, 5.0],
        }
    )
    known = op.State({lake.storage: pl.col("lake"), bypass.flow: pl.col("bypass")}, past=past)
    system = cast(Any, problem()._case(forecast(start, 12), known, None)[1]["system"])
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
    table = forecast(start, 24)
    plan = problem(*limits)
    first = plan.solve(table, state, time_limit="2s")
    noon = start + timedelta(hours=7)
    core = json.loads(first._solution.remaining_case(7.0))
    later = table.filter(pl.col("time") >= noon)
    ours = json.loads(json.dumps(plan._case(later, first.state_at(noon), None)[1]))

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
    table = forecast(datetime(2026, 1, 1), 60)
    plan = problem((station.power.mean(every="12h") >= 6).or_pay(80), bypass.flow >= 2)
    now, known, previous = table["time"][0], state, None
    storages = []
    for _ in range(3):
        horizon = table.filter(pl.col("time").is_between(now, now + timedelta(hours=36), "left"))
        schedule = plan.solve(horizon, known, start=previous, time_limit="2s")
        assert schedule.verified
        now += timedelta(hours=12)
        out = 3600 * float(schedule[station.flow + bypass.flow][:12].sum())
        filled = schedule[lake.storage][12] - schedule[lake.storage][0]
        assert filled == pytest.approx(6.0 * 12 * 3600 - out, abs=1.0)
        storages.append((schedule[lake.storage][0], schedule[lake.storage][12]))
        known, previous = schedule.state_at(now), schedule
    assert all(a[1] == pytest.approx(b[0], abs=1.0) for a, b in pairwise(storages))


def test_a_state_belongs_to_its_time() -> None:
    table = forecast(datetime(2026, 1, 1), 24)
    first = problem().solve(table, state, time_limit="2s")
    known = first.state_at(datetime(2026, 1, 1, 6))
    with pytest.raises(op.InputError, match="the state is from"):
        problem().solve(table, known)
