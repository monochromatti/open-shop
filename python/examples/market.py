"""Two units that sell energy and reserves, with a cut table for the water that is left."""

from datetime import datetime, timedelta

import openshop as op


class Market(op.Watercourse):
    spot = op.Input()
    fcr_price = op.Input()

    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    units = tuple(
        op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=100)
        for _ in range(2)
    )
    station = op.Plant(lake, sea, units)

    # Up to 6 MW for frequency containment, of which 3 MW are owed.
    fcr = op.Reserve(units, response="30s", up_price=fcr_price)
    owed = (fcr.up >= 3).or_pay(300)
    offered = fcr.up <= 6

    price = spot
    # Water is worth more when prices are high, and less when the lake is full.
    above = lake.storage - 3e6
    terminal_value = op.by_price(
        {
            30.0: op.minimum(24_000 + 0.007 * above, 24_000 + 0.004 * above),
            60.0: op.minimum(45_000 + 0.014 * above, 45_000 + 0.008 * above),
        }
    )


market = Market()
start = datetime(2026, 3, 2)
forecast = op.Forecast(
    op.times(start, start + timedelta(days=1), every="1h"),
    {
        market.spot: [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3,
        market.fcr_price: 12.0,
        market.lake.inflow: 6.0,
    },
)
state = {market.lake.storage: 3e6}


def main() -> None:
    market.validate(forecast, state)
    schedule = market.solve(forecast, state, time_limit="10s")
    print(schedule)
    print(schedule.income)
    first = market.units[0]
    held = schedule.select(market.station.power, market.fcr.up, first=market.fcr.up.on(first))
    print(held)
    print("missing reserves cost", schedule.limits[market.owed].cost)


if __name__ == "__main__":
    main()
