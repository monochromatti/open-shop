"""Two stations that meet in a river above a small forebay, as in `examples/data/cascade.json`."""

import openshop as op


class Cascade(op.Watercourse):
    spot = op.Input()

    upper_a = op.Reservoir(storage=(3e6, 6e6), level=op.Polynomial(5e6, 500.0, 2e-5, 1e-12))
    upper_b = op.Reservoir(storage=(1e6, 4e6), level=op.Polynomial(3e6, 450.0, 2.5e-5))
    forebay = op.Reservoir(storage=(0, 1000), level=op.Polynomial(0.0, 100.0, 0.01))
    tailwater = op.Boundary(level=350.0)
    sea = op.Boundary(level=20.0)

    # Two tunnels meet the first station.
    intake = op.Junction()
    main = op.Tunnel(upper_a, intake, capacity=35, passage=op.Loss(0.015))
    parallel = op.Tunnel(intake, upper_a, capacity=20, passage=op.Loss(0.06))

    # Both stations discharge into rivers that meet, part again and end in the forebay.
    outfall_a, outfall_b = op.RiverJunction(name="outfall_a"), op.RiverJunction(name="outfall_b")
    merge = op.RiverJunction()
    fork = op.RiverJunction()
    river_a = op.River(outfall_a, merge, capacity=35, delay="15m")
    river_b = op.River(outfall_b, merge, capacity=20, delay="45m")
    combined = op.River(merge, fork, capacity=50, delay="15m")
    left = op.River(fork, forebay, capacity=30, delay="30m", share=0.6)
    right = op.River(fork, forebay, capacity=20, delay="1h15m", share=0.4)

    a = op.Turbine(
        flow=(8, 30),
        power=(1, 50),
        head=(50, 200),
        efficiency=op.Quadratic(
            0.92, best_flow=25, flow_curvature=3e-4, best_head=140, head_curvature=1e-6
        ),
        penstock_loss=0.002,
        start_cost=100,
    )
    b = op.Turbine(
        flow=(5, 15),
        power=(1, 25),
        head=(40, 150),
        efficiency=op.Quadratic(0.91, best_flow=12, flow_curvature=4e-4),
        start_cost=60,
    )
    lower = op.Turbine(
        flow=(5, 45),
        power=(1, 50),
        head=(70, 100),
        efficiency=op.Quadratic(
            0.92, best_flow=30, flow_curvature=1e-4, best_head=85, head_curvature=1e-5
        ),
        start_cost=80,
    )
    station_a = op.Plant(intake, tailwater, [a], into=river_a)
    station_b = op.Plant(upper_b, tailwater, [b], into=river_b)
    lower_station = op.Plant(forebay, sea, [lower])

    price = spot
    terminal_value = (
        0.005 * upper_a.storage
        + 0.004 * upper_b.storage
        + 0.002 * left.storage
        + 0.002 * right.storage
    )


c = Cascade()

# Times are hours, and the first two intervals last half an hour.
forecast = op.Forecast(
    [0.0, 0.5, 1.0, 2.0],
    {
        c.spot: [-20.0, 35.0, 150.0, 90.0],
        c.upper_a.inflow: {0.0: 5.0, 1.0: 8.0},
        c.upper_b.inflow: {0.0: 2.0, 1.0: 3.0},
        c.forebay.inflow: 0.0,
    },
)
state = op.State(
    {
        c.upper_a.storage: 5e6,
        c.upper_b.storage: 3e6,
        c.forebay.storage: 500.0,
        **{unit.running: {-1.0: 1.0} for unit in (c.a, c.b, c.lower)},
        c.river_a.flow: {-4.0: 10.0},
        c.river_b.flow: {-4.0: 5.0},
        c.combined.flow: {-4.0: 15.0},
        c.left.flow: {-4.0: 9.0},
        c.right.flow: {-4.0: 6.0},
    }
)


def main() -> None:
    schedule = c.solve(forecast, state, time_limit="10s")
    print(schedule)
    arriving = c.left.arrival + c.right.arrival
    print(schedule.select(c.a.flow, c.b.flow, c.lower.flow, c.intake.level, arriving=arriving))
    print(schedule.trace(c.forebay.storage))


if __name__ == "__main__":
    main()
