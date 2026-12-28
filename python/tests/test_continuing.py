"""What a case remembers of the schedule before it."""

import json
from datetime import timedelta
from itertools import pairwise
from typing import Any

import pytest

import straum as op
from straum import _native

from .helpers import START, Course, bypass, case, g1, hour, lake, lowered, station, valley


def dry(hours: int = 24) -> op.Case:
    return case(START, hours).observe({bypass.flow: 0.0, bypass.arrival: 0.0})


@pytest.fixture(scope="module")
def day() -> op.Schedule:
    return dry().limit(least=bypass.flow >= 2).solve(time_limit="1s")


def test_a_day_follows_the_schedule_of_the_day_before(day: op.Schedule) -> None:
    """The next case starts where the schedule ends, and knows all of it."""
    tomorrow = case(hour(24), 24).continue_from(day)
    assert tomorrow.start == day.end
    stated = lowered(tomorrow)
    assert stated["system"]["reservoirs"][0]["initial_storage"] == pytest.approx(
        day[lake.storage.at(day.end)][0]
    )
    power = Course(stated["system"]["units"][0]["history"]["power"])
    assert power.total(-24, 0) == pytest.approx(sum(day[station.power]))
    change = station.power.change(every="1d").abs()
    second = tomorrow.limit(change=change <= 0.5).solve(time_limit="1s")
    means = [sum(schedule[station.power]) / 24 for schedule in (day, second)]
    assert abs(means[1] - means[0]) <= 0.5 + 1e-3
    assert second.limits["change"].values[0] == pytest.approx(means[1] - means[0], abs=1e-6)


def test_the_past_of_arrivals_is_that_of_the_core(day: op.Schedule) -> None:
    """The core keeps it for each limit, and Python for each river."""
    known = (
        dry()
        .observe({g1.flow: 0.0})
        .limit(
            least=bypass.flow >= 2, outlet=(station.flow + bypass.arrival).mean(rolling="6h") >= 0
        )
    )
    schedule = known.solve(time_limit="1s")
    core = json.loads(schedule._solution.restart_case(12.0))["limits"][1]["history"]
    ours = lowered(known.continue_from(schedule, at=hour(12)))["limits"][1]["history"]
    core["times"] = [t - 12 for t in core["times"]]
    for a, b in pairwise(range(-12, 1)):
        assert Course(ours).total(a, b) == pytest.approx(Course(core).total(a, b), abs=1e-6)
    # What was observed before the schedule remains.
    assert ours["times"][0] < -8000


def test_a_range_counts_the_level_of_the_morning() -> None:
    morning = {START: 104.0, hour(12): 100.0}
    known = (
        case(hour(12), 12)
        .observe({lake.level: morning})
        .expect({lake.water_value: 0.0})
        .limit(day=lake.level.range(every="1d") <= 6.0)
    )
    assert lowered(known)["limits"][0]["window"] == {"periods": [-12, 12]}
    assert min(known.solve(time_limit="1s").trace(lake.level)) >= 98 - 1e-3


def test_a_range_counts_what_the_schedule_did(day: op.Schedule) -> None:
    afternoon = case(START, 24).continue_from(day, at=hour(12))
    stated = lowered(afternoon.limit(day=lake.level.range(every="1d") <= 6.0))
    assert stated["limits"][0]["window"] == {"periods": [-12, 12]}
    past = stated["system"]["reservoirs"][0]["history"]
    hourly = dict(zip(past["times"], [v[0] for v in past["values"]], strict=False))
    for h in range(12):
        assert hourly[h - 12] == pytest.approx(day[lake.storage][h])


def test_a_day_that_is_continued_twice_is_known_from_its_start(day: op.Schedule) -> None:
    morning = dry().continue_from(day, at=hour(6))
    noon = morning.continue_from(morning.solve(time_limit="1s"), at=hour(12))
    stated = lowered(
        noon.limit(
            level=lake.level.range(every="1d") <= 6.0, out=bypass.arrival.mean(every="1d") >= 0
        )
    )
    assert [row["window"] for row in stated["limits"]] == [{"periods": [-12, 12]}] * 2
    past = stated["system"]["reservoirs"][0]["history"]
    assert past["values"][0][0] == pytest.approx(day[lake.storage][0])


def test_a_new_limit_has_the_past_of_its_own_quantity(day: op.Schedule) -> None:
    """A name that stood for a limit on arrivals now stands for one on discharge."""
    whole = (START, hour(24))
    known = dry().limit(least=bypass.flow >= 2, mean=bypass.arrival.mean(between=whole) >= 1)
    noon = known.continue_from(known.solve(time_limit="1s"), at=hour(12))
    assert (
        "history"
        not in lowered(noon.limit(mean=station.flow.mean(between=whole) >= 1))["limits"][1]
    )
    noon.limit(mean=station.power.mean(between=whole) >= 0).validate()


def test_calendar_periods_of_arrivals_continue(day: op.Schedule) -> None:
    noon = dry().continue_from(day, at=hour(12)).limit(daily=bypass.arrival.mean(every="1d") >= 0)
    schedule = noon.solve(time_limit="1s")
    done, rest = day[bypass.arrival][:12], schedule[bypass.arrival]
    assert schedule.limits["daily"].values[0] == pytest.approx((sum(done) + sum(rest)) / 24)


def test_observed_arrivals_correct_those_of_the_schedule(day: op.Schedule) -> None:
    noon = dry().continue_from(day, at=hour(12)).limit(mean=bypass.arrival.mean(rolling="6h") >= 0)

    def past(known: op.Case) -> Course:
        return Course(lowered(known)["limits"][0]["history"])

    scheduled = past(noon)
    dried = past(noon.observe({bypass.arrival: {hour(9): 0.0}}))
    assert dried.total(-12, -3) == pytest.approx(scheduled.total(-12, -3))
    assert scheduled.total(-3, 0) > 1
    assert dried.total(-3, 0) == 0
    assert past(noon.observe({bypass.arrival: 0.0})).total(-12, 0) == 0


def stopping() -> tuple[op.Case, op.Schedule]:
    """A unit that runs for five hours, and is stopped as planned."""
    base = case(START, 12)
    on = g1.running == {START: 1, hour(5): 0}
    return base, base.limit(on=on).solve(time_limit="1s")


def test_a_trip_before_a_scheduled_stop() -> None:
    base, schedule = stopping()
    six = base.continue_from(schedule, at=hour(6))
    tripped = lowered(six.observe({g1.running: {hour(4.25): 0}}))["system"]["units"][0]["history"]
    for name, quantity in (("flow", g1.flow), ("power", g1.power)):
        past, planned = Course(tripped[name]), schedule[quantity]
        assert past.total(-6, -1.75) == pytest.approx(sum(planned[:4]) + planned[4] / 4)
        assert past.total(-1.75, 0) == 0


def test_a_unit_that_never_started() -> None:
    base, schedule = stopping()
    never = base.continue_from(schedule, at=hour(6)).observe({g1.running: {START: 0}})
    history = lowered(never)["system"]["units"][0]["history"]
    assert Course(history["power"]).total(-6, 0) == 0
    never.validate()


def test_what_a_unit_did_against_the_schedule_is_unknown() -> None:
    base = case(START, 12)
    on = g1.running == {START: 0, hour(5): 1}
    six = base.continue_from(base.limit(on=on).solve(time_limit="1s"), at=hour(6))
    earlier = lowered(six.observe({g1.running: {hour(4): 1}}))["system"]["units"][0]["history"]
    assert not earlier["power"]["times"]
    assert not earlier["flow"]["times"]


def test_the_latest_change_bounds_the_last_interval() -> None:
    base, schedule = stopping()
    three = base.continue_from(schedule, at=hour(3))
    late = {g1.running: {hour(2.75): 0}}
    assert lowered(three.observe(late))["previous_interval_hours"] == pytest.approx(0.25)
    # One that is known to be earlier does not make the interval longer again.
    earlier = three.observe(late).observe({g1.running: {hour(0.5): 0}})
    assert lowered(earlier)["previous_interval_hours"] == pytest.approx(0.25)


def test_a_moment_that_has_passed_limits_nothing(day: op.Schedule) -> None:
    known = case(START, 24).limit(noon=(lake.storage.at(hour(12)) >= 2.9e6).or_pay(1.0))
    lower = known.continue_from(day, at=hour(12)).observe({lake.storage: 2.8e6})
    schedule = lower.solve(time_limit="1s")
    assert schedule.verified
    assert schedule.income.limits == 0
    assert not schedule.limits


def test_a_limit_that_cannot_be_kept_gives_no_schedule(day: op.Schedule) -> None:
    """The core returns the schedule that it started from, which breaks the limit."""
    known = case(START, 24).limit(full=lake.storage.at(hour(2)) >= 3.9e6).continue_from(day)
    with pytest.raises((op.NoSolutionError, op.InfeasibleError)):
        known.solve(time_limit="1s")


def test_an_earlier_schedule_is_where_the_solver_starts(
    day: op.Schedule, monkeypatch: pytest.MonkeyPatch
) -> None:
    given: list[tuple[object, float]] = []
    solve = _native.solve

    def noted(case: str, *, start: _native.Solution | None, shift: float, **options: Any) -> object:
        given.append((start, shift))
        return solve(case, start=start, shift=shift, **options)

    monkeypatch.setattr(_native, "solve", noted)
    same = dry().limit(least=bypass.flow >= 2)
    again = same.continue_from(day).solve(time_limit="1s")
    assert again.objective >= day.objective - 1e-6 * abs(day.objective)
    same.continue_from(day, at=hour(12)).solve(time_limit="1s")
    case(hour(24), 24).continue_from(day).solve(time_limit="1s")
    # Its clock begins twelve hours before that of the afternoon.
    assert given == [(day._solution, 0.0), (day._solution, -12.0), (None, 0.0)]


def test_schedules_of_other_watercourses_are_refused(day: op.Schedule) -> None:
    other = op.Watercourse([op.Plant(lake, station.target, [g1.start_cost(1)], name="Other")])
    known = other.case(START, hour(24), every="1h")
    with pytest.raises(op.InputError, match="another watercourse"):
        known.continue_from(day)
    assert valley.case(START, hour(24), every="1h").continue_from(day)


def test_errors_name_the_quantity(day: op.Schedule) -> None:
    noon = dry().continue_from(day, at=hour(12))
    with pytest.raises(op.InputError, match=r"Bypass\.arrival: the past needs a time"):
        noon.observe({bypass.arrival: {hour(20): 1.0}})


def test_solve_start_warm_starts_forecasts_longer_window_and_static_changes(
    day: op.Schedule, monkeypatch: pytest.MonkeyPatch
) -> None:
    given: list[tuple[object, float]] = []
    solve = _native.solve

    def noted(case: str, *, start: _native.Solution | None, shift: float, **options: Any) -> object:
        given.append((start, shift))
        return solve(case, start=start, shift=shift, **options)

    monkeypatch.setattr(_native, "solve", noted)

    # Forecast, inflow, planned production and water value changes on the same window.
    updated = (
        dry()
        .expect({valley.price: 80.0, lake.inflow: 4.0, lake.water_value: 0.005})
        .limit(planned=station.power >= 5.0)
        .solve(start=day, time_limit="5s")
    )
    assert updated.verified
    assert min(updated[station.power]) >= 5.0 - 1e-3

    # Longer window with forecasts further into the future.
    longer = (
        dry(48)
        .expect({valley.price: 60.0, lake.inflow: 6.0, lake.water_value: 0.008})
        .solve(start=day, time_limit="5s")
    )
    assert longer.verified
    assert len(longer[station.power]) == 48

    # Static watercourse change (changed reservoir level curve and turbine efficiency).
    new_lake = op.Reservoir(
        storage=(1e6, 4e6),
        level={1e6: 62.0, 4e6: 118.0},
        name="Lake",
    )
    new_g1 = (
        op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.85, name="G1")
        .penstock_loss(0.002)
        .start_cost(50)
    )
    new_station = op.Plant(new_lake, station.target, [new_g1], name="Station")
    new_valley = op.Watercourse([new_station])
    changed = (
        new_valley.case(START, hour(24), every="1h")
        .observe({new_lake.level: 100.0})
        .expect({new_valley.price: 55.0, new_lake.inflow: 6.0, new_lake.water_value: 0.009})
        .solve(start=day, time_limit="5s")
    )
    assert changed.verified
    assert given == [(day._solution, 0.0), (day._solution, 0.0), (day._solution, 0.0)]

    # Unrelated watercourse with no matching units, rivers or tunnels is refused.
    other_unit = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="U9")
    other = op.Watercourse([op.Plant(lake, station.target, [other_unit], name="Other")])
    unrelated = (
        other.case(START, hour(24), every="1h")
        .observe({lake.level: 100.0})
        .expect({other.price: 50.0, lake.inflow: 6.0, lake.water_value: 0.009})
    )
    with pytest.raises(op.InputError, match="shares no"):
        unrelated.solve(start=day, time_limit="1s")

    # Mixing float-hour and datetime clocks is refused in both directions.
    numbered = (
        valley.case(0, 24, every="1h")
        .observe({lake.level: 100.0, bypass.flow: 0.0, bypass.arrival: 0.0})
        .expect({valley.price: 50.0, lake.inflow: 6.0, lake.water_value: 0.009})
    )
    with pytest.raises(op.InputError, match="same kind of time"):
        numbered.solve(start=day, time_limit="1s")  # ty: ignore[invalid-argument-type]
    float_schedule = numbered.solve(time_limit="1s")
    with pytest.raises(op.InputError, match="same kind of time"):
        dry().solve(start=float_schedule, time_limit="1s")  # ty: ignore[invalid-argument-type]


def test_solve_start_handles_shifted_windows_float_hours_and_precedence(
    day: op.Schedule, monkeypatch: pytest.MonkeyPatch
) -> None:
    from datetime import UTC
    from zoneinfo import ZoneInfo

    given: list[tuple[object, float]] = []
    solve = _native.solve

    def noted(case: str, *, start: _native.Solution | None, shift: float, **options: Any) -> object:
        given.append((start, shift))
        return solve(case, start=start, shift=shift, **options)

    monkeypatch.setattr(_native, "solve", noted)

    # Shifted later and longer window (shift = -6.0) and shifted earlier (shift = +3.0).
    later = case(hour(6), 30).observe({bypass.flow: 0.0, bypass.arrival: 0.0})
    assert later.solve(start=day, time_limit="5s").verified
    earlier = case(START - timedelta(hours=3), 12).observe({bypass.flow: 0.0, bypass.arrival: 0.0})
    assert earlier.solve(start=day, time_limit="5s").verified

    # Explicit `start=` overrides `continue_from`'s warm-start while keeping its state.
    alt = dry().expect({valley.price: 90.0}).solve(time_limit="2s")
    overridden = dry().continue_from(day, at=hour(12)).solve(start=alt, time_limit="5s")
    assert overridden.verified

    # Shifted float-hour window.
    float_first = (
        valley.case(0, 12, every="1h")
        .observe({lake.level: 100.0, bypass.flow: 0.0, bypass.arrival: 0.0})
        .expect({valley.price: 50.0, lake.inflow: 6.0, lake.water_value: 0.009})
        .solve(time_limit="2s")
    )
    float_next = (
        valley.case(6, 24, every="1h")
        .observe({lake.level: 100.0, bypass.flow: 0.0, bypass.arrival: 0.0})
        .expect({valley.price: 60.0, lake.inflow: 6.0, lake.water_value: 0.009})
        .solve(start=float_first, time_limit="5s")
    )
    assert float_next.verified

    # Aware time zones (UTC -> Europe/Oslo) align in physical time; naive vs aware is refused.
    oslo = ZoneInfo("Europe/Oslo")
    utc_start = START.replace(tzinfo=UTC)
    utc_schedule = (
        valley.case(utc_start, utc_start + timedelta(hours=6), every="1h")
        .observe({lake.level: 100.0, bypass.flow: 0.0, bypass.arrival: 0.0})
        .expect({valley.price: 50.0, lake.inflow: 6.0, lake.water_value: 0.009})
        .solve(time_limit="2s")
    )
    oslo_start = (utc_start + timedelta(hours=2)).astimezone(oslo)
    oslo_schedule = (
        valley.case(oslo_start, oslo_start + timedelta(hours=8), every="1h")
        .observe({lake.level: 100.0, bypass.flow: 0.0, bypass.arrival: 0.0})
        .expect({valley.price: 55.0, lake.inflow: 6.0, lake.water_value: 0.009})
        .solve(start=utc_schedule, time_limit="5s")
    )
    assert oslo_schedule.verified
    with pytest.raises(op.InputError, match="time zone"):
        dry().solve(start=utc_schedule, time_limit="1s")

    assert given == [
        (day._solution, -6.0),
        (day._solution, 3.0),
        (None, 0.0),
        (alt._solution, -12.0),
        (None, 0.0),
        (float_first._solution, 0.0),
        (None, 0.0),
        (utc_schedule._solution, -2.0),
    ]


def test_times_read_from_a_schedule_are_dates(day: op.Schedule) -> None:
    """A type checker knows it, so that they can be moved and compared."""
    tomorrow = valley.case(day.end, day.end + timedelta(days=1), every="1h")
    assert tomorrow.start.hour == 0
    assert (day[station.power].times[3] - day.start) == timedelta(hours=3)
