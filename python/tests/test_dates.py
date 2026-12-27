"""Series from a database: where their values belong, and what is refused."""

import math
from collections.abc import Iterable
from datetime import UTC, date, datetime, timedelta
from fractions import Fraction
from typing import Any, cast

import pytest

import openshop as op

from .helpers import OSLO, START, Rows, bypass, case, g1, hour, lake, lowered, sea, station, valley


def autumn(hours: int = 25) -> list[datetime]:
    first = datetime(2026, 10, 25, tzinfo=OSLO).astimezone(UTC)
    return [(first + timedelta(hours=h)).astimezone(OSLO) for h in range(hours)]


NUMBERS = [float(h) for h in range(25)]


@pytest.mark.parametrize("values", [NUMBERS, Rows(NUMBERS, autumn())], ids=["list", "dated"])
def test_the_hour_that_clocks_repeat_has_two_values(values: op.Values) -> None:
    """25 values for the day in autumn that has 25 hours."""
    known = case(datetime(2026, 10, 25, tzinfo=OSLO), 25)
    stated = lowered(
        known.expect({valley.price: values, lake.inflow: values}).limit(
            cap=station.power <= values, ramp=station.power.rate().abs() <= values
        )
    )
    price = {"times": NUMBERS, "values": NUMBERS}
    assert stated["prices"] == price
    assert stated["system"]["reservoirs"][0]["inflow"] == price
    assert stated["limits"][0]["max"] == price
    assert stated["limits"][1]["min"]["values"] == [-v for v in NUMBERS]
    past = Rows(NUMBERS[:5], autumn(5))
    known = case(autumn(6)[5], 10).observe(
        {bypass.flow: past, lake.level: Rows([100] * 5, past.index)}
    )
    river = lowered(known)["system"]["rivers"][0]["history"]
    assert river == {"times": [-5, -4, -3, -2, -1, 0], "values": [0, 1, 2, 3, 4]}


def test_missing_rows_are_not_filled() -> None:
    hours = [*range(8), *range(16, 24)]
    gap = Rows([20.0] * 16, map(hour, hours))
    why = "no value is known from 2026-01-01 08:00:00 to 2026-01-01 16:00:00"
    with pytest.raises(op.InputError, match=f"price: {why}"):
        case(START, 24).expect({valley.price: gap}).validate()
    with pytest.raises(op.InputError, match=f"cap: {why}"):
        case(START, 24).limit(cap=station.power <= gap).validate()
    case(START, 6).expect({valley.price: gap}).validate()  # The gap lies after the case.
    steps = dict(zip(map(hour, hours), gap, strict=True))
    case(START, 24).expect({valley.price: steps}).validate()


@pytest.mark.parametrize(
    "hours",
    [
        [*(h / 4 for h in range(8)), *range(2, 24)],  # Quarters, then hours.
        [*range(22), *(22 + h / 4 for h in range(8))],
    ],
)
def test_the_resolution_of_a_series_may_change(hours: list[float]) -> None:
    times = [hour(h) for h in hours]
    known = valley.case(times[0], hour(24), every={hour(0): "15m"})
    known.observe({lake.storage: 3e6}).expect(
        {valley.price: Rows(hours, times), lake.inflow: 6.0, lake.water_value: 0.01}
    ).validate()


@pytest.mark.parametrize("day", [datetime(2026, 3, 27), datetime(2026, 10, 23)])
def test_a_daily_series_covers_days_of_every_length(day: datetime) -> None:
    days = [(day + timedelta(days=d)).replace(tzinfo=OSLO) for d in range(4)]
    for count in (2, 3, 4):  # The last day is the one before, on, or after the change.
        hours = (
            round((days[count - 1] + timedelta(days=1)).timestamp() - days[0].timestamp()) // 3600
        )
        case(days[0], hours).expect({lake.inflow: Rows([5.0] * count, days[:count])}).validate()


def test_an_outage_that_ends_does_not_last_for_ever() -> None:
    out = Rows([0.0] * 4, [hour(8 + h) for h in range(4)])
    with pytest.raises(op.InputError, match="out: the first value is from 2026-01-01 08:00"):
        case(START, 24).limit(out=g1.running <= out).validate()
    with pytest.raises(op.InputError, match="out: known until 2026-01-01 12:00"):
        case(hour(8), 24).limit(out=g1.running <= out).validate()
    # A limit on one period needs values for that period alone.
    within = station.power.mean(between=(hour(8), hour(12))) <= Rows([9.0] * 4, out.index)
    case(START, 24).limit(within=within).validate()


def test_one_row_does_not_say_how_long_it_lasts() -> None:
    with pytest.raises(op.InputError, match="does not say how long its value lasts"):
        case(START, 24).expect({lake.inflow: Rows([5.0], [START])})


@pytest.mark.parametrize(
    ("index", "message"),
    [
        ([str(hour(h)) for h in range(24)], "index of a series holds str, not times"),
        ([h / 1 for h in range(24)], "index of a series holds float, not times"),
        (reversed(range(24)), "out of order, or some are missing"),
        ([hour(0), *(hour(h) for h in range(23))], "there are two values at 2026-01-01 00:00"),
    ],
)
def test_an_index_that_says_something_else_is_refused(
    index: Iterable[object], message: str
) -> None:
    with pytest.raises(op.InputError, match=message):
        case(START, 24).expect({valley.price: Rows(range(24), index)}).validate()


def test_rows_that_are_counted_have_an_order() -> None:
    """A part of a table keeps the numbers of its rows."""
    part = Rows(NUMBERS[:24], range(48, 72))
    assert lowered(case(START, 24).expect({valley.price: part}))["prices"]["values"] == NUMBERS[:24]


def test_dates_without_a_time_are_midnight() -> None:
    days = [date(2026, 1, 1), date(2026, 1, 2)]
    stated = lowered(case(START, 48).expect({lake.inflow: Rows([5.0, 7.0], days)}))
    assert stated["system"]["reservoirs"][0]["inflow"] == {"times": [0, 24], "values": [5, 7]}


def test_values_change_when_decisions_can() -> None:
    quarters = Rows(range(96), [hour(h / 4) for h in range(96)])
    why = "changes at 2026-01-01 00:15:00, within the interval from 2026-01-01 00:00:00"
    with pytest.raises(op.InputError, match=f"price: it {why}"):
        case(START, 24).expect({valley.price: quarters}).validate()
    with pytest.raises(op.InputError, match=f"cap: it {why}"):
        case(START, 24).limit(cap=station.power <= quarters).validate()
    with pytest.raises(op.InputError, match=r"G1\.flow: it changes at 2026-01-01 00:30:00"):
        case(START, 24).simulate({g1.flow: {START: 10.0, hour(0.5): 20.0}, bypass.flow: 0.0})


def test_a_total_has_one_bound_in_each_period() -> None:
    daily = station.power.total(every="1d")
    with pytest.raises(op.InputError, match="bound of a total changes between 2026-01-01"):
        case(START, 48).limit(most=daily <= {START: 100.0, hour(12): 200.0}).validate()
    case(START, 48).limit(most=daily <= {START: 100.0, hour(24): 200.0}).validate()


def test_a_bound_for_each_interval_holds_for_the_change_into_the_first() -> None:
    """Its values begin at the start, but the first change is one from before it."""
    known = case(START, 6).observe({g1.running: 1, g1.flow: 5.0, g1.power: 5.0})
    for bound in (3.0, [3.0] * 6):
        ramped = known.limit(ramp=station.power.rate().abs() <= bound).solve(time_limit="1s")
        assert ramped[station.power][0] <= 8.0 + 1e-3


def test_a_bound_for_each_interval_holds_for_a_period_that_has_begun() -> None:
    known = case(hour(6), 18).observe({g1.power: {START: 0.0}})
    for bound in (4.0, [4.0] * 18):
        schedule = known.limit(cap=station.power.mean(every="1d") <= bound).solve(time_limit="1s")
        assert sum(schedule[station.power]) / 24 <= 4.0 + 1e-3


def test_numbers_of_other_libraries_count() -> None:
    rate = station.power.rate().abs() <= cast(Any, Fraction(12))
    assert lowered(case(START, 6).limit(ramp=rate))["limits"][0]["min"] == -12
    flow = station.flow + cast(Any, Fraction(2)) <= 20
    assert lowered(case(START, 6).limit(cap=flow))["limits"][0]["quantity"]["flow"]["inflow"] == 2


def test_mistakes_are_explained() -> None:
    known = case(START, 24)
    power = station.power
    with pytest.raises(op.InputError, match="write '10s'"):
        known.solve(time_limit=10)  # ty: ignore[invalid-argument-type]
    with pytest.raises(op.InputError, match="price comes from outside: use expect"):
        known.observe({valley.price: 30.0})  # ty: ignore[invalid-argument-type]
    with pytest.raises(op.InputError, match=r"cannot observe Bypass\.running"):
        known.observe({bypass.running: 1})
    with pytest.raises(op.InputError, match="where nothing is limited, write -inf"):
        known.limit(least=power >= {START: 3.0, hour(5): math.inf}).validate()
    with pytest.raises(op.InputError, match=r"high: Lake\.level is 100 at the start"):
        known.limit(high=lake.level >= 110).validate()
    with pytest.raises(op.InputError, match="named grd; there are none"):
        known.drop("grd")
    with pytest.raises(op.InputError, match="takes units, not plants"):
        known.limit(x=op.at_most_one(station, g1)).validate()  # ty: ignore[invalid-argument-type]
    with pytest.raises(TypeError, match="not differences"):
        power - g1.power  # ty: ignore[unsupported-operator]
    with pytest.raises(op.InputError, match="write the quantity first"):
        known.limit(cap=Rows([power <= 3.0] * 24, map(hour, range(24))))
    with pytest.raises(op.InputError, match="transit= to by_price"):
        cut = op.minimum(0.01 * lake.storage, transit={bypass.storage: lake.storage})
        op.by_price({30.0: cut})
    with pytest.raises(op.InputError, match="G1 is not the unit of that name"):
        op.Watercourse([station, op.Reserve([g1.start_cost(9)], response="30s", name="FCR")])
    assert sea.level != lake.level


def test_a_series_may_go_from_quarters_to_hours_and_back() -> None:
    hours = [*(h / 4 for h in range(8)), *range(2, 20), *(20 + h / 4 for h in range(16))]
    known = valley.case(START, hour(24), every="15m").observe({lake.storage: 3e6})
    prices = Rows(hours, map(hour, hours))
    known.expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.01}).validate()


def test_a_set_has_no_order() -> None:
    for values in ({9.0, 2.0}, {5.0: 1, 7.0: 2}.keys()):
        with pytest.raises(op.InputError, match="not a number, a column or a mapping"):
            case(START, 2).expect({valley.price: values})  # ty: ignore[invalid-argument-type]
