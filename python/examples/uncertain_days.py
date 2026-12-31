"""A small pond below a large lake, planned today for prices and inflows that are uncertain later.

The pond fills or empties in about two days. What its water is worth tonight depends on
the days that follow, which have forecasts only: percentiles of the price and an ensemble of
the inflow. All data are made up. Replace `world` by your own archive.
"""

import math
import random
from collections.abc import Mapping, Sequence
from datetime import datetime, timedelta

import straum as op


class Valley(op.Watercourse):
    lake = op.Reservoir(storage=(0, 400e6), level={0: 300.0, 400e6: 330.0})
    pond = op.Reservoir(storage=(0, 2e6), level={0: 148.0, 2e6: 154.0})
    outfall = op.Boundary(level=160.0)
    sea = op.Boundary(level=55.0)
    upper_unit = op.Turbine(
        flow=(10, 25), power=(1, 45), head=(100, 190), efficiency=op.Quadratic(0.92, 20, 5e-4)
    ).start_cost(150)
    lower_unit = op.Turbine(
        flow=(8, 22), power=(1, 25), head=(70, 110), efficiency=op.Quadratic(0.92, 18, 6e-4)
    ).start_cost(100)
    below_upper = op.RiverJunction()
    tailrace = op.River(below_upper, pond, capacity=40).delay("1h")
    upper = op.Plant(lake, outfall, [upper_unit]).into(tailrace)
    lower = op.Plant(pond, sea, [lower_unit])
    spill = op.River(pond, sea, capacity=200)


valley = Valley()
lake, pond, tailrace = valley.lake, valley.pond, valley.tailrace

TODAY = datetime(2026, 3, 2)
DAY = timedelta(days=1)
DAYS_AHEAD = 4
LAKE_VALUE, POND_VALUE = 0.029, 0.0105
"""Currency for a m³, from a seasonal plan."""
VOLUMES = [0.0, 0.5e6, 1e6, 1.5e6, 2e6]


# Made-up weather and market: two numbers that drift from day to day.

PRICE_DRIFT, RAIN_DRIFT = 0.8, 0.7


def prices(level: float) -> list[float]:
    mean = 48 * math.exp(0.3 * level)
    return [mean * (1 + 0.35 * math.sin((hour - 8) * math.pi / 12)) for hour in range(24)]


def inflow(rain: float) -> list[float]:
    return [6 * math.exp(0.8 * rain)] * 24


def drift(value: float, share: float, days: int, noise: float) -> float:
    """Value some days later, for a standard normal `noise`."""
    return math.pow(share, days) * value + math.sqrt(1 - math.pow(share, 2 * days)) * noise


def price_forecast(level: float, days: int) -> op.Percentiles:
    normal = {10: -1.2816, 30: -0.5244, 50: 0.0, 70: 0.5244, 90: 1.2816}
    return op.Percentiles(
        {p: prices(drift(level, PRICE_DRIFT, days, z)) for p, z in normal.items()}
    )


def inflow_forecast(rain: float, days: int, random: random.Random) -> op.Ensemble:
    return op.Ensemble(inflow(drift(rain, RAIN_DRIFT, days, random.gauss())) for _ in range(30))


def world(mornings: int, seed: int = 1) -> list[op.Morning]:
    """What each morning of the past forecast for the days ahead of it, and what came."""
    chance = random.Random(seed)
    days = [(chance.gauss(), chance.gauss())]
    for _ in range(mornings + DAYS_AHEAD):
        level, rain = days[-1]
        days.append(
            (
                drift(level, PRICE_DRIFT, 1, chance.gauss()),
                drift(rain, RAIN_DRIFT, 1, chance.gauss()),
            )
        )
    ahead = range(1, DAYS_AHEAD + 1)
    return [
        {
            "price": [(price_forecast(days[d][0], k), prices(days[d + k][0])) for k in ahead],
            "inflow": [
                (inflow_forecast(days[d][1], k, chance), inflow(days[d + k][1])) for k in ahead
            ],
        }
        for d in range(mornings)
    ]


def outlook_from(level: float, rain: float, persistence: op.Persistence) -> op.Outlook:
    chance = random.Random(2)
    ahead = range(1, DAYS_AHEAD + 1)
    return op.Outlook(
        {
            "price": [price_forecast(level, k) for k in ahead],
            "inflow": [inflow_forecast(rain, k, chance) for k in ahead],
        },
        persistence,
        bands={"price": (0, 100 / 3, 200 / 3, 100), "inflow": (0, 70, 90, 100)},
    )


SEASON = LAKE_VALUE * lake.storage + POND_VALUE * pond.storage + POND_VALUE * tailrace.storage


def day_case(
    start: datetime,
    price: Sequence[float],
    water: Sequence[float],
    income: op.TerminalValue = SEASON,
) -> op.Case:
    """One day with known prices and inflow, and what the water left after it will earn."""
    return (
        valley.case(start, start + DAY, every="1h")
        .observe({lake.storage: 200e6, pond.storage: 1.2e6})
        .expect(
            {
                valley.price: price,
                lake.inflow: 12.0,
                pond.inflow: water,
                valley.future_income: income,
            }
        )
    )


def later_day(day: int, values: Mapping[str, list[float]]) -> op.Case:
    return day_case(TODAY + (day + 1) * DAY, values["price"], values["inflow"])


def water_values(outlook: op.Outlook) -> op.FutureValue:
    return op.value_future(
        outlook,
        later_day,
        {pond.storage: VOLUMES},
        transit={tailrace.storage: pond.storage},
        absolute_gap=30.0,
        time_limit="10s",
    )


def main() -> None:
    persistence = op.Persistence.from_archive(world(300))
    for name, days in persistence.reliability.items():
        for k, found in enumerate(days, 1):
            error = f"{found.error:+.2f} ± {found.standard_error:.2f}"
            print(f"{name}, {k} days ahead: error {error}, spread {found.spread:.2f}")

    level, rain = 0.5, 1.0
    outlook = outlook_from(level, rain, persistence)
    future = water_values(outlook)
    print("the samples lie below the cuts by at most", max(future.excess.values()))
    print("largest gap of a day:", future.largest_gap)

    known = prices(level), inflow(rain)
    fixed = day_case(TODAY, *known).solve(absolute_gap=30.0)
    income = LAKE_VALUE * lake.storage + future.value
    planned = day_case(TODAY, *known, income).solve(absolute_gap=30.0)
    for name, schedule in (("fixed water value", fixed), ("uncertain days", planned)):
        left = schedule[pond.storage.at(schedule.end)][0]
        print(f"{name}: {left:,.0f} m³ left in the pond")


if __name__ == "__main__":
    main()
