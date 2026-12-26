"""One lake and one station: solve a day, read the plan, and continue at noon."""

from datetime import datetime, timedelta

import polars as pl

import openshop as op

# The watercourse. Nothing here changes from run to run.
lake = op.Reservoir(
    "Lake", storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0}, inflow=pl.col("inflow")
)
sea = op.Boundary("Sea", level=20.0)
g1 = op.Turbine("G1", flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, start_cost=100)
station = op.Plant("Station", lake, sea, [g1])

# What restricts it, and what water and power are worth.
problem = op.Problem(
    [station],
    price=pl.col("price"),
    limits=[
        abs(station.power.rate()) <= 12,
        (station.power.mean(every="12h") >= 6).or_pay(80),
    ],
    terminal_value=0.009 * lake.storage,
)

start = datetime(2026, 3, 2)
forecast = pl.DataFrame(
    {
        "time": [start + timedelta(hours=h) for h in range(24)],
        "price": [30.0] * 6 + [70.0] * 4 + [45.0] * 7 + [90.0] * 4 + [35.0] * 3,
        "inflow": [6.0] * 24,
    }
)
state = op.State({lake.storage: 3e6, station.units[0].running: False})


def main() -> None:
    schedule = problem.solve(forecast, state, time_limit="10s")
    print(schedule)
    print(schedule.income)
    print(schedule.select(lake.level, station.power, running=g1.running))
    print(schedule[station.power.total(every="1d")].item(), "MWh")

    # The morning has been carried out, and prices have risen since.
    noon = start + timedelta(hours=12)
    later = forecast.filter(pl.col("time") >= noon).with_columns(pl.col("price") * 1.1)
    print(problem.solve(later, schedule.state_at(noon), start=schedule, time_limit="10s"))


if __name__ == "__main__":
    main()
