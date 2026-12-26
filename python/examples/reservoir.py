"""One lake and one station: solve a day, read the plan, and continue at noon."""

from datetime import datetime, timedelta

import openshop as op


class Valley(op.Watercourse):
    """What does not change from run to run."""

    spot = op.Input()

    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=100)
    station = op.Plant(lake, sea, [g1])

    price = spot
    terminal_value = 0.009 * lake.storage

    ramp = abs(station.power.rate()) <= 12
    firm = (station.power.mean(every="12h") >= 6).or_pay(80)


valley = Valley()

# What is known about one day, and where it begins.
start = datetime(2026, 3, 2)
forecast = op.Forecast(
    op.times(start, start + timedelta(days=1), every="1h"),
    {
        valley.spot: [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3,
        valley.lake.inflow: 6.0,
    },
)
state = {valley.lake.storage: 3e6, valley.g1.running: 0}


def main() -> None:
    lake, station = valley.lake, valley.station
    schedule = valley.solve(forecast, state, time_limit="10s")
    print(schedule)
    print(schedule.income)
    print(schedule.select(valley.spot, lake.level, station.power, running=valley.g1.running))
    print(schedule[station.power.total(every="1d")][0], "MWh")
    print("ramp cost", schedule.limits[valley.ramp].cost)

    # The morning has been carried out, a gauge shows less water, and prices have risen.
    noon = start + timedelta(hours=12)
    now = schedule.state_at(noon) | {lake.storage: 2.9e6}
    higher = forecast | {valley.spot: [1.1 * price for price in forecast[valley.spot]]}
    print(valley.solve(higher, now, start=schedule, time_limit="10s"))


if __name__ == "__main__":
    main()
