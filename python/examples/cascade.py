"""Two stations that meet in a river above a small forebay, as in `examples/data/cascade.json`."""

import openshop as op

upper_a = op.Reservoir(
    "Upper A",
    storage=(3e6, 6e6),
    level=op.Polynomial(5e6, 500.0, 2e-5, 1e-12),
)
upper_b = op.Reservoir(
    "Upper B",
    storage=(1e6, 4e6),
    level=op.Polynomial(3e6, 450.0, 2.5e-5),
)
forebay = op.Reservoir("Forebay", storage=(0, 1000), level=op.Polynomial(0.0, 100.0, 0.01))
tailwater = op.Boundary("Tailwater", level=350.0)
sea = op.Boundary("Sea", level=20.0)
intake = op.Junction("Intake", head=(350, 550))

# Both stations discharge into rivers that meet, part again and end in the forebay.
merge, fork = op.RiverJunction("Merge"), op.RiverJunction("Fork")
river_a = op.River("River A", op.RiverJunction("Outfall A"), merge, capacity=35, delay="15m")
river_b = op.River("River B", op.RiverJunction("Outfall B"), merge, capacity=20, delay="45m")
combined = op.River("Combined", merge, fork, capacity=50, delay="15m")
left = op.River("Left", fork, forebay, capacity=30, delay="30m", share=0.6)
right = op.River("Right", fork, forebay, capacity=20, delay="1h15m", share=0.4)

main_tunnel = op.Tunnel("Main", upper_a, intake, capacity=35, passage=op.Loss(0.015))
parallel = op.Tunnel("Parallel", intake, upper_a, capacity=20, passage=op.Loss(0.06))

a = op.Turbine(
    "A",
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
    "B",
    flow=(5, 15),
    power=(1, 25),
    head=(40, 150),
    efficiency=op.Quadratic(0.91, best_flow=12, flow_curvature=4e-4),
    start_cost=60,
)
lower = op.Turbine(
    "Lower",
    flow=(5, 45),
    power=(1, 50),
    head=(70, 100),
    efficiency=op.Quadratic(
        0.92, best_flow=30, flow_curvature=1e-4, best_head=85, head_curvature=1e-5
    ),
    start_cost=80,
)

spot = op.Input("spot")
problem = op.Problem(
    [
        main_tunnel,
        parallel,
        op.Plant("Station A", intake, tailwater, [a], into=river_a),
        op.Plant("Station B", upper_b, tailwater, [b], into=river_b),
        op.Plant("Lower station", forebay, sea, [lower]),
        combined,
        left,
        right,
    ],
    price=spot,
    terminal_value=(
        0.005 * upper_a.storage
        + 0.004 * upper_b.storage
        + 0.002 * left.storage
        + 0.002 * right.storage
    ),
)

# Times are hours, and the first two intervals last half an hour.
forecast = op.Forecast(
    [0.0, 0.5, 1.0, 2.0],
    {
        spot: [-20.0, 35.0, 150.0, 90.0],
        upper_a.inflow: {0.0: 5.0, 1.0: 8.0},
        upper_b.inflow: {0.0: 2.0, 1.0: 3.0},
        forebay.inflow: 0.0,
    },
)
state = op.State(
    {
        upper_a.storage: 5e6,
        upper_b.storage: 3e6,
        forebay.storage: 500.0,
        **{unit.running: {-1.0: 1.0} for unit in (a, b, lower)},
        river_a.flow: {-4.0: 10.0},
        river_b.flow: {-4.0: 5.0},
        combined.flow: {-4.0: 15.0},
        left.flow: {-4.0: 9.0},
        right.flow: {-4.0: 6.0},
    }
)


def main() -> None:
    schedule = problem.solve(forecast, state, time_limit="10s")
    print(schedule)
    print(schedule.select(a.flow, b.flow, lower.flow, arriving=left.arrival + right.arrival))
    print(schedule.trace(forebay.storage))


if __name__ == "__main__":
    main()
