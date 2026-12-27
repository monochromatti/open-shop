"""One lake and one station: solve a day, compare studies, and continue at noon."""

from datetime import datetime, timedelta

import openshop as op


class Valley(op.Watercourse):
    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9).start_cost(100)
    station = op.Plant(lake, sea, [g1])


valley = Valley()
lake, station, g1 = valley.lake, valley.station, valley.g1

start = datetime(2026, 3, 2)
noon, end = start + timedelta(hours=12), start + timedelta(days=1)
prices = [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3

base = (
    valley.case(start, end, every="1h")
    .observe({lake.level: 100.0})
    .expect({valley.price: prices, lake.inflow: 6.0, lake.water_value: 0.009})
    .limit(
        ramp=station.power.rate().abs() <= 12,
        firm=(station.power.mean(every="12h") >= 6).or_pay(80),
    )
)


def main() -> None:
    schedule = base.solve(time_limit="10s")
    print(schedule)
    print(schedule.income)
    print(schedule.select(valley.price, lake.level, station.power, running=g1.running))
    print(schedule[station.power.total(every="1d")][0], "MWh")
    print("missing firm power cost", schedule.limits["firm"].cost)

    # Studies are other cases.
    print("free to ramp:", base.drop("ramp").solve(time_limit="5s"))
    outage = base.limit(outage=g1.running <= {start: 0, noon: 1})
    print("repair until noon:", outage.solve(time_limit="5s"))

    # The morning has been carried out, a gauge shows less water, and prices have risen.
    afternoon = (
        base.continue_from(schedule, at=noon)
        .observe({lake.level: 97.5})
        .expect({valley.price: [1.1 * price for price in prices[12:]]})
    )
    print("afternoon:", afternoon.solve(time_limit="10s"))


if __name__ == "__main__":
    main()
