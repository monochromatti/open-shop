"""Calendar time, partial periods, and schedules that continue each other."""

import json
from datetime import datetime, timedelta
from itertools import pairwise
from typing import Any, cast
from zoneinfo import ZoneInfo

import pytest

import openshop as op
from openshop._clock import Clock, times

lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0}, name="Lake")
sea = op.Boundary(level=20.0, name="Sea")
g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="G1")
g1 = g1.start_cost(50)
station = op.Plant(lake, sea, [g1], name="Station")
bypass = op.River(lake, sea, capacity=10, name="Bypass").delay("90m")
valley = op.Watercourse([station, bypass])


def case(start: datetime, hours: int) -> op.Case:
    end = Clock(start).time(hours)
    prices = [30.0 + 40.0 * (h % 12 in (4, 5, 6, 7)) for h in range(hours)]
    return (
        valley.case(start, end, every="1h")
        .observe({lake.storage: 3e6})
        .expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.01})
    )


def lowered(known: op.Case) -> dict[str, Any]:
    return cast(dict[str, Any], json.loads(json.dumps(known._for_core()[0])))


def windows(limit: op.Rule, known: op.Case) -> list[Any]:
    return lowered(known.limit(it=limit))["limits"]


OSLO = ZoneInfo("Europe/Oslo")


def spring() -> op.Case:
    """Two days, the first of which has 23 hours."""
    return case(datetime(2026, 3, 29, tzinfo=OSLO), 47)


def test_a_day_follows_the_calendar_when_clocks_change() -> None:
    row = windows(station.power.total(every="1d") >= 180, spring())[0]
    assert row["window"] == {"periods": [0, 23, 47]}
    rates = {"times": [0, 23], "values": pytest.approx([180 / 23, 180 / 24])}
    assert row["min"] == rates
    assert spring().times[11] == datetime(2026, 3, 29, 12, tzinfo=OSLO)


def test_a_total_reads_back_in_its_own_unit() -> None:
    daily = station.power.total(every="1d") >= 180
    schedule = spring().limit(daily=daily).solve(time_limit="10s")
    seen = schedule.limits["daily"].values
    assert list(seen) == pytest.approx(list(schedule[station.power.total(every="1d")]))
    assert min(seen) >= 180 - 1e-3
    assert seen.times[1] == datetime(2026, 3, 30, tzinfo=OSLO)


def test_partial_periods_are_never_ignored_silently() -> None:
    known = case(datetime(2026, 1, 1, 6), 24)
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
    known = case(datetime(2026, 1, 1, 6), 18).observe({g1.power: {datetime(2026, 1, 1): 8.0}})
    row = windows(station.power.mean(every="1d") >= 5, known)[0]
    assert row["window"] == {"periods": [-6, 18]}


def test_measured_past_comes_with_its_times() -> None:
    start = datetime(2026, 1, 1, 6)
    past = [start - timedelta(hours=h) for h in (3, 2, 1)]
    known = case(start, 12).observe(
        {
            lake.storage: dict(zip(past, [2.9e6, 3.0e6, 3.1e6], strict=True)),
            bypass.flow: dict(zip(past, [4.0, 5.0, 5.0], strict=True)),
        }
    )
    system = lowered(known)["system"]
    assert system["reservoirs"][0]["initial_storage"] == 3.1e6
    assert system["rivers"][0]["history"] == {"times": [-3, -2, 0], "values": [4, 5]}


def test_a_schedule_continues_as_the_core_continues_it() -> None:
    """`continue_from` must keep all that `SchedulingProblem::restart_case` keeps."""
    start = datetime(2026, 1, 1)
    base = case(start, 24).limit(
        firm=(station.power.mean(every="12h") >= 6).or_pay(80),
        ramp=bypass.flow.rate().abs() <= 3,
        least=bypass.flow >= 2,
    )
    first = base.solve(time_limit="2s")
    core = json.loads(first._solution.carry_out(7.0))
    ours = lowered(base.continue_from(first, at=start + timedelta(hours=7)))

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
    previous: op.Schedule | None = None
    storages = []
    for k in range(3):
        now = start + timedelta(hours=12 * k)
        known = case(now, 36).limit(
            firm=(station.power.mean(every="12h") >= 6).or_pay(80), least=bypass.flow >= 2
        )
        if previous is not None:
            known = known.continue_from(previous)
        schedule = known.solve(time_limit="2s")
        assert schedule.verified
        assert schedule.start == now
        out = 3600 * sum(schedule[station.flow + bypass.flow][:12])
        filled = schedule[lake.storage][12] - schedule[lake.storage][0]
        assert filled == pytest.approx(6.0 * 12 * 3600 - out, abs=1.0)
        storages.append((schedule[lake.storage][0], schedule[lake.storage][12]))
        previous = schedule
    assert all(a[1] == pytest.approx(b[0], abs=1.0) for a, b in pairwise(storages))


def test_a_measurement_corrects_one_thing_at_noon() -> None:
    """The start stays at noon, and all else is as the schedule left it."""
    start = datetime(2026, 1, 1)
    noon = start + timedelta(hours=12)
    base = case(start, 24).limit(least=bypass.flow >= 2)
    morning = base.solve(time_limit="2s")
    carried = base.continue_from(morning, at=noon)
    corrected = carried.observe({lake.level: 97.5})
    assert corrected.start == noon
    before, after = (lowered(known)["system"] for known in (carried, corrected))
    assert after["reservoirs"][0].pop("initial_storage") == pytest.approx(2.875e6)
    assert before["reservoirs"][0].pop("initial_storage") == pytest.approx(
        morning[lake.storage][12]
    )
    assert before["units"] == after["units"]
    assert before["rivers"] == after["rivers"]
    # Prices keep their times: those of the afternoon count.
    rest = corrected.solve(time_limit="2s")
    assert list(rest[valley.price]) == list(morning[valley.price])[12:]
    with pytest.raises(op.InputError, match="not between two intervals"):
        base.continue_from(morning, at=noon + timedelta(minutes=20))
    with pytest.raises(op.InputError, match="lies outside the case"):
        base.continue_from(morning, at=start + timedelta(days=2))


def tripping() -> tuple[op.Case, op.Schedule]:
    """A unit that must run for eight hours of twelve."""
    base = case(datetime(2026, 1, 1), 12).limit(on=g1.running >= [1] * 8 + [0] * 4)
    return base, base.solve(time_limit="2s")


def test_a_trip_keeps_the_past_before_it() -> None:
    base, first = tripping()
    start = datetime(2026, 1, 1)
    six = base.drop("on").continue_from(first, at=start + timedelta(hours=6))
    before = lowered(six)["system"]["units"][0]["history"]
    tripped = six.observe({g1.running: {start + timedelta(hours=5, minutes=10): 0}})
    after = lowered(tripped)
    history = after["system"]["units"][0]["history"]
    at = pytest.approx(-5 / 6)
    assert history["on"] == {"times": [-6, at, 0], "values": [1, 0]}
    # Flow and power are as scheduled until the trip, and then zero.
    for name in ("flow", "power"):
        old, new = Course(before[name]), Course(history[name])
        assert new.total(-6, -5 / 6) == pytest.approx(old.total(-6, -5 / 6))
        assert new.total(-5 / 6, 0) == pytest.approx(0, abs=1e-9)
    assert after["previous_interval_hours"] == pytest.approx(5 / 6)
    assert "then 0 from 2026-01-01 05:10:00" in repr(tripped)
    # A mean and a ramp that look back accept it, and the unit may start again.
    limits = {
        "firm": (station.power.mean(every="12h") >= 6).or_pay(80),
        "ramp": station.power.rate().abs() <= 5,
    }
    schedule = tripped.limit(**limits).solve(time_limit="2s")
    assert schedule.verified
    scheduled = Course(history["power"]).total(-6, 0) + sum(schedule[station.power])
    assert schedule.limits["firm"].values[0] == pytest.approx(scheduled / 12)


class Course:
    """The past in JSON, with constant values."""

    def __init__(self, history: dict[str, list[float]]) -> None:
        self.windows = list(zip(pairwise(history["times"]), history["values"], strict=True))

    def total(self, a: float, b: float) -> float:
        overlap = (max(0.0, min(b, d) - max(a, c)) * v for (c, d), v in self.windows)
        return sum(overlap)


def test_a_number_says_how_a_unit_is_just_now() -> None:
    base, first = tripping()
    six = base.drop("on").continue_from(first, at=datetime(2026, 1, 1, 6))
    scheduled = lowered(six)
    assert lowered(six.observe({g1.running: 1})) == scheduled  # As the schedule left it.
    history = lowered(six.observe({g1.running: 0}))["system"]["units"][0]["history"]
    assert history["power"]["times"][-2:] == [pytest.approx(-1 / 3600), 0]
    assert history["power"]["values"][-1] == 0
    # What a unit does that somebody has started is not known.
    ten = base.drop("on").limit(off=g1.running <= [1] * 8 + [0] * 4).solve(time_limit="2s")
    started = base.drop("on").continue_from(ten, at=datetime(2026, 1, 1, 10))
    unit = lowered(started.observe({g1.running: 1}))["system"]["units"][0]
    assert unit["history"]["on"]["values"][-1] == 1
    assert not unit["history"]["power"]["times"]


def test_a_trip_counts_in_a_limit_on_flow_and_arrivals() -> None:
    """The limit has a past of its own, in which the lost flow must be missing."""
    outlet = station.flow + bypass.arrival
    start = datetime(2026, 1, 1)
    base = (
        case(start, 12)
        .observe({bypass.flow: 0.0, bypass.arrival: 0.0})
        .limit(
            on=g1.running >= 1,
            mean=(outlet.mean(between=(start, start + timedelta(hours=12)))) >= 1,
        )
    )
    first = base.solve(time_limit="2s")
    six = base.drop("on").continue_from(first, at=start + timedelta(hours=6))
    trip = {g1.running: {start + timedelta(hours=5): 0}}

    def past(known: op.Case) -> float:
        return Course(lowered(known)["limits"][0]["history"]).total(-6, 0)

    lost = first[station.flow][5]
    assert lost > 0
    assert past(six) - past(six.observe(trip)) == pytest.approx(lost)


def test_steps_can_change_length() -> None:
    start = datetime(2026, 1, 1)
    later = start + timedelta(hours=1)
    known = valley.case(start, start + timedelta(hours=3), every={start: "15m", later: "1h"})
    assert len(known.times) == 6
    assert known.times[4:] == (later, start + timedelta(hours=2))
    with pytest.raises(op.InputError, match="first step begins at the start"):
        valley.case(start, later, every={later: "1h"})
    with pytest.raises(op.InputError, match="end after its start"):
        valley.case(start, start, every="1h")


class Dated(list[float]):
    """As a series of pandas: values with an index of dates."""

    def __init__(self, values: list[float], index: list[datetime]) -> None:
        super().__init__(values)
        self.index = index  # ty: ignore[invalid-assignment]


def test_dates_decide_where_values_belong() -> None:
    start = datetime(2026, 1, 1)
    known = case(start, 24)

    def prices(first: datetime, count: int) -> Dated:
        times = [first + timedelta(hours=h) for h in range(count)]
        return Dated([float(h) for h in range(count)], times)

    # A longer series is cut to the case.
    longer = known.expect({valley.price: prices(start - timedelta(hours=5), 48)})
    assert list(longer.solve(time_limit="1s")[valley.price]) == [5.0 + h for h in range(24)]
    with pytest.raises(op.InputError, match="price: known until 2026-01-01 06:00"):
        known.expect({valley.price: prices(start, 6)}).validate()
    with pytest.raises(op.InputError, match="price: known until 2025"):
        known.expect({valley.price: prices(start - timedelta(days=300), 24)}).validate()
    with pytest.raises(op.InputError, match="price: the first value is from"):
        known.expect({valley.price: prices(start + timedelta(hours=1), 24)}).validate()
    with pytest.raises(op.InputError, match=r"Lake\.inflow: known until 2026-01-01 06:00"):
        known.expect({lake.inflow: prices(start, 6)}).validate()
    known.expect({lake.inflow: {start: 5.0, start + timedelta(hours=1): 6.0}}).validate()
    with pytest.raises(op.InputError, match="cap: known until 2026-01-01 06:00"):
        known.limit(cap=station.power <= prices(start, 6)).validate()
    known.limit(cap=station.power <= {start: 9.0}).validate()  # Steps hold until they change.
    late = station.power <= {start + timedelta(days=2): 9.0}
    with pytest.raises(op.InputError, match="cap: its values begin after the case"):
        known.limit(cap=late).validate()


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
    days = times(start, start + timedelta(days=3), every="1d")
    assert [t.hour for t in days] == [12, 12, 12]
    assert len(times(autumn.origin or start, days[1] + timedelta(hours=12), every="1h")) == 25
    assert times(0.0, 1.0, every="15m") == (0.0, 0.25, 0.5, 0.75)
