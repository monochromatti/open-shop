"""Programs that a type checker must accept, with names that users need for their own."""

from collections.abc import Iterable
from datetime import datetime, timedelta
from typing import assert_type

import straum as op

from .helpers import case, lake, station, valley


def soft(limit: op.PriceableLimit, price: float) -> op.PriceableLimit:
    return limit.or_pay(price)


def forecast(day: float) -> dict[op.Expectable, op.Values]:
    return {valley.price: [day] * 24, lake.inflow: 6, lake.water_value: 0.01}


def report(schedule: op.Schedule, shown: Iterable[op.Readable]) -> list[op.Series]:
    return [schedule[quantity] for quantity in shown]


def rolling(first: op.Schedule) -> op.Case:
    """Times read from a schedule are dates."""
    assert_type(first.end, datetime)
    assert_type(first[lake.level].times, tuple[datetime, ...])
    following = valley.case(first.end, first.end + timedelta(days=1), every="1h")
    _ = following.expect(forecast(first.end.hour)).solve(start=first)
    return following.continue_from(first).expect(forecast(first.end.hour))


def numbered() -> op.Schedule[float]:
    """A case may also count hours."""
    known = valley.case(0, 24, every="1h")
    assert_type(known, op.Case[float])
    return known.solve()


def whole_numbers() -> None:
    """The keys of a mapping in a variable may be integers."""
    prices = {30: 0.009 * lake.storage, 60: 0.012 * lake.storage}
    case(datetime(2026, 1, 1), 24).expect({valley.future_income: op.by_price(prices)})
    hill = {80: {5: 0.8, 20: 0.9}, 100: {5: 0.82, 20: 0.91}}
    op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=op.Hill(hill))
    op.PumpCurve({90: (9.0, 0.8), 110: (5.0, 0.7)})


def limits() -> dict[str, op.Rule]:
    return {"firm": soft(station.power >= 3, 80), "daily": station.power.mean(every="1d") <= 9}
