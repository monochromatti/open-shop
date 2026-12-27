"""Two units that sell energy and reserves, with a cut table for the water that is left."""

from datetime import datetime, timedelta

import openshop as op


class Market(op.Watercourse):
    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    units = tuple(
        op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9).start_cost(100)
        for _ in range(2)
    )
    station = op.Plant(lake, sea, units)
    fcr = op.Reserve(units, response="30s")


market = Market()
start = datetime(2026, 3, 2)

# Water is worth more when prices are high, and less when the lake is full.
above = market.lake.storage - 3e6
future = op.by_price(
    {
        30.0: op.minimum(24_000 + 0.007 * above, 24_000 + 0.004 * above),
        60.0: op.minimum(45_000 + 0.014 * above, 45_000 + 0.008 * above),
    }
)

case = (
    market.case(start, start + timedelta(days=1), every="1h")
    .observe({market.lake.storage: 3e6})
    .expect(
        {
            market.price: [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3,
            market.fcr.up.price: 12.0,
            market.lake.inflow: 6.0,
            market.future_income: future,
        }
    )
    # Up to 6 MW for frequency containment, of which 3 MW are owed.
    .limit(owed=(market.fcr.up >= 3).or_pay(300), offered=market.fcr.up <= 6)
)


def main() -> None:
    schedule = case.validate().solve(time_limit="10s")
    print(schedule)
    print(schedule.income)
    first = market.units[0]
    print(schedule.select(market.station.power, market.fcr.up, first=market.fcr.up.on(first)))
    print("missing reserves cost", schedule.limits["owed"].cost)


if __name__ == "__main__":
    main()
