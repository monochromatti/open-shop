"""One lake and one station: solve a day, read the plan, and continue at noon."""

from datetime import datetime, timedelta

import openshop as op

# The watercourse. Nothing here changes from run to run.
lake = op.Reservoir("Lake", storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
sea = op.Boundary("Sea", level=20.0)
g1 = op.Turbine("G1", flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=100)
station = op.Plant("Station", lake, sea, [g1])

# What restricts it, and what water and power are worth.
spot = op.Input("spot")
problem = op.Problem(
    [station],
    price=spot,
    limits=[
        abs(station.power.rate()) <= 12,
        (station.power.mean(every="12h") >= 6).or_pay(80),
    ],
    terminal_value=0.009 * lake.storage,
)

# What is known about one day, and where it begins.
start = datetime(2026, 3, 2)
forecast = op.Forecast(
    op.times(start, start + timedelta(days=1), every="1h"),
    {
        spot: [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3,
        lake.inflow: 6.0,
    },
)
state = op.State({lake.storage: 3e6, g1.running: False})


def main() -> None:
    schedule = problem.solve(forecast, state, time_limit="10s")
    print(schedule)
    print(schedule.income)
    print(schedule.select(spot, lake.level, station.power, running=g1.running))
    print(schedule[station.power.total(every="1d")][0], "MWh")
    for limit, outcome in schedule.limits.items():
        print(f"{limit!r}: cost {outcome.cost:.2f}")

    # The morning has been carried out, a gauge shows less water, and prices have risen.
    noon = start + timedelta(hours=12)
    now = schedule.state_at(noon) | {lake.storage: 2.9e6}
    higher = forecast | {spot: [1.1 * price for price in forecast[spot]]}
    print(problem.solve(higher, now, start=schedule, time_limit="10s"))


if __name__ == "__main__":
    main()
