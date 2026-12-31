"""Plan one day at a time when the prices and floods after it are uncertain.

A seasonal lake feeds a pond that takes two days to empty and spills in a flood. Each morning
shows the state `s` of the day: its price level, and whether a flood has begun. With `x` m³ in
the pond in the morning, the best income of the day and all that follows is

    V(x, s) = max over schedules of  income of the day + value of water left in the lake + W(x', s)
    W(x', s) = sum over tomorrow's states s' of  P(s' | s) V(x', s')

where `x'` is what the pond holds in the evening. Working backwards, each day is solved from a few
pond volumes in every state, and the least concave function through the results gives the cuts
that approximate W the day before. No plan can use tomorrow's state, only its probability.

The lake is so large that a few days do not change the value of its water, which is given here.
It would come from a seasonal model. A small lake would need volumes of its own to start from.

The comparison is a mean forecast, which sees every later day as an average of its states.
"""

import math
import random
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from statistics import fmean, stdev
from typing import NamedTuple, cast

import straum as op

HOUR = math.pi / 12
"""An hour as an angle of the day."""
CREST = 4.2e6
"""Storage at which the pond begins to spill, m³."""


class Valley(op.Watercourse):
    # 400 million m³ is half a year at full flow.
    lake = op.Reservoir(storage=(0, 400e6), level={0: 300.0, 400e6: 330.0})
    pond = op.Reservoir(storage=(0, 5e6), level={0: 148.0, 5e6: 154.5})
    sea = op.Boundary(level=55.0)
    tail = op.Boundary(level=160.0)

    river = op.River(op.RiverJunction(name="outfall"), pond, capacity=40).delay("1h")
    flood = op.River(op.RiverJunction(name="below_the_crest"), sea, capacity=150)
    crest = op.Tunnel(pond, flood, capacity=150).passage(
        op.Orifice(
            floor=148 + 6.5 * CREST / 5e6,
            section=op.Section({0.0: 40.0, 1.0: 40.0}, open_top=True),
        )
    )
    upper = op.Turbine(
        flow=(10, 25), power=(1, 45), head=(100, 190), efficiency=op.Quadratic(0.92, 20, 5e-4)
    ).start_cost(150)
    lower = op.Turbine(
        flow=(8, 22), power=(1, 25), head=(70, 110), efficiency=op.Quadratic(0.92, 18, 6e-4)
    ).start_cost(100)
    upper_station = op.Plant(lake, tail, [upper]).into(river)
    lower_station = op.Plant(pond, sea, [lower])


v = Valley()
LAKE_START, POND_START = 200e6, 0.75 * CREST
LAKE_WORTH = 0.029
"""Value of water in the lake, currency/m³."""
POND_WORTH = 0.0105
"""Value of water in the pond after the last day that is looked at, currency/m³."""
PONDS = [CREST * share for share in (0.02, 0.25, 0.5, 0.7, 0.85, 0.95, 1.0, 1.1)]
"""Volumes to solve a day from. The last one is above the crest, where water is worth little."""


class State(NamedTuple):
    """What a morning shows."""

    price: int
    """Low, middle or high price of the day."""
    flood: int
    """No flood, or its first or second day."""


LEVELS = (32.0, 48.0, 64.0)
NEXT_LEVEL = ((0.75, 0.25, 0.0), (0.2, 0.6, 0.2), (0.0, 0.25, 0.75))
FLOOD_BEGINS = 0.12
STATES = [State(price, flood) for price in range(3) for flood in range(3)]
START = State(1, 0)


def tomorrow(state: State) -> dict[State, float]:
    """Probabilities of tomorrow's states."""
    floods = {2: 1.0} if state.flood == 1 else {0: 1 - FLOOD_BEGINS, 1: FLOOD_BEGINS}
    levels = enumerate(NEXT_LEVEL[state.price])
    return {State(k, f): p * q for k, p in levels if p > 0 for f, q in floods.items()}


class Day(NamedTuple):
    price: list[float]
    inflow: list[float]
    """Into the pond, m³/s."""


def day(state: State) -> Day:
    shape = [1 + 0.35 * math.sin((h - 8) * HOUR) + 0.1 * math.sin(2 * h * HOUR) for h in range(24)]
    inflow = 44.0 if state.flood else 4.0
    return Day([LEVELS[state.price] * x for x in shape], [inflow] * 24)


def mean_days(state: State, count: int) -> list[Day]:
    """The mean forecast of the days after one in this state."""
    chance, days = {state: 1.0}, list[Day]()
    for _ in range(count):
        later = dict.fromkeys(STATES, 0.0)
        for s, p in chance.items():
            for after, q in tomorrow(s).items():
                later[after] += p * q
        chance = later
        known = [(day(s), p) for s, p in chance.items()]
        days.append(
            Day(
                [sum(p * d.price[h] for d, p in known) for h in range(24)],
                [sum(p * d.inflow[h] for d, p in known) for h in range(24)],
            )
        )
    return days


class Cut(NamedTuple):
    constant: float
    slope: float
    """Currency/m³ in the pond."""


type Cuts = Sequence[Cut]
AT_THE_END: Cuts = [Cut(0.0, POND_WORTH)]


def worth(cuts: Cuts, pond: float) -> float:
    return min(c.constant + c.slope * pond for c in cuts)


def least_concave(pond: Sequence[float], income: Sequence[float]) -> list[Cut]:
    """The least concave function that is nowhere below a sample, for increasing volumes."""

    def slope(a: tuple[float, float], b: tuple[float, float]) -> float:
        return (b[1] - a[1]) / (b[0] - a[0])

    corners = list[tuple[float, float]]()
    for point in zip(pond, income, strict=True):
        while len(corners) > 1 and slope(corners[-1], point) >= slope(corners[-2], corners[-1]):
            corners.pop()
        corners.append(point)
    return [Cut(a[1] - slope(a, b) * a[0], slope(a, b)) for a, b in pairwise(corners)]


def case(
    known: Day, cuts: Cuts, *, pond: float = POND_START, before: op.Schedule[float] | None = None
) -> op.Case[float]:
    """One day, from a pond volume with all units stopped, or after another day."""
    start = 0.0
    if before is not None:
        start, pond = before.end, before[v.pond.storage.at(before.end)][0]
    # The river takes an hour, and its water at midnight is on the way to the pond.
    on_the_way = max(0.0, min(cuts, key=lambda c: c.constant + c.slope * pond).slope)
    lake = LAKE_WORTH * (v.lake.storage - LAKE_START)
    stated = v.case(start, start + 24, every="1h").expect(
        {
            v.price: known.price,
            v.pond.inflow: known.inflow,
            v.lake.inflow: 12.0,
            v.river.water_value: on_the_way,
            v.future_income: op.minimum(
                *(c.constant + lake + c.slope * v.pond.storage for c in cuts)
            ),
        }
    )
    if before is not None:
        return stated.continue_from(before)
    return stated.observe(
        {
            v.lake.storage: LAKE_START,
            v.pond.storage: pond,
            v.upper.running: 0,
            v.lower.running: 0,
            v.river.flow: {-2.0: 0.0},
        }
    )


def solve(problem: op.Case[float]) -> op.Schedule[float]:
    try:
        return problem.solve(time_limit="1s", gap=3e-4)
    except op.GapNotReachedError as error:
        return cast("op.Schedule[float]", error.schedule)


def solve_all(problems: Iterable[op.Case[float]]) -> list[op.Schedule[float]]:
    # Each solve uses several threads itself.
    with ThreadPoolExecutor(3) as pool:
        return list(pool.map(solve, problems))


def values(days: Mapping[State, Day], cuts: Mapping[State, Cuts]) -> dict[State, list[float]]:
    """V at every volume in `PONDS`, for a day in each state with cuts for its evening. The
    objective counts the change in water value, so the value in the morning is added."""
    solved = iter(solve_all(case(days[s], cuts[s], pond=x) for s in STATES for x in PONDS))
    return {s: [next(solved).objective + worth(cuts[s], x) for x in PONDS] for s in STATES}


def day_by_day(count: int) -> Mapping[State, Cuts]:
    """W in every state, from the average over tomorrow's states."""
    cuts: Mapping[State, Cuts] = dict.fromkeys(STATES, AT_THE_END)
    known = {s: day(s) for s in STATES}
    for _ in range(count):
        after = values(known, cuts)
        cuts = {
            s: least_concave(
                PONDS,
                [sum(p * after[t][i] for t, p in tomorrow(s).items()) for i in range(len(PONDS))],
            )
            for s in STATES
        }
    return cuts


def from_the_mean(count: int) -> Mapping[State, Cuts]:
    """What the mean forecast makes of W: one certain sequence of days after every state."""
    cuts: Mapping[State, Cuts] = dict.fromkeys(STATES, AT_THE_END)
    forecasts = {s: mean_days(s, count) for s in STATES}
    for k in reversed(range(count)):
        after = values({s: days[k] for s, days in forecasts.items()}, cuts)
        cuts = {s: least_concave(PONDS, after[s]) for s in STATES}
    return cuts


def simulate(
    path: Sequence[State], cuts: Mapping[State, Cuts], left: Mapping[State, Cuts]
) -> float:
    """Income of planning every day of a path in the morning, seeing only its state, with
    the value of the water that is left."""
    done: op.Schedule[float] | None = None
    income = 0.0
    for state in path:
        done = solve(case(day(state), cuts[state], before=done))
        income += done.income.energy - done.income.starts
    assert done is not None
    lake, pond = (done[r.storage.at(done.end)][0] for r in (v.lake, v.pond))
    pond += 3600 * done[v.upper.flow][-1]  # still in the river
    return income + LAKE_WORTH * (lake - LAKE_START) + worth(left[path[-1]], pond)


def paths(count: int, days: int, seed: int) -> list[list[State]]:
    draw = random.Random(seed)
    result = []
    for _ in range(count):
        path = [START]
        while len(path) < days:
            chance = tomorrow(path[-1])
            path += draw.choices(list(chance), list(chance.values()))
        result.append(path)
    return result


def main() -> None:
    # Takes a few minutes.
    look_ahead = 10
    plans = {
        "mean forecast": from_the_mean(look_ahead),
        "day by day": day_by_day(look_ahead),
    }
    print("Value of water in the pond after a middle price, currency/m³")
    for name, cuts in plans.items():
        for state, weather in ((START, "no flood"), (State(1, 1), "flood goes on")):
            slopes = [
                (worth(cuts[state], b) - worth(cuts[state], a)) / (b - a)
                for a, b in ((0.0, 0.25 * CREST), (0.75 * CREST, CREST))
            ]
            print(f"  {name:14} {weather:14} {slopes[0]:.4f} near empty {slopes[1]:.4f} near full")

    # Water left at the end is valued alike, by the cuts that know the probabilities.
    left = plans["day by day"]
    tried = paths(16, 12, seed=1)
    with ThreadPoolExecutor(3) as pool:
        income = {
            name: list(pool.map(lambda path, cuts=cuts: simulate(path, cuts, left), tried))
            for name, cuts in plans.items()
        }
    mean, stepwise = income.values()
    gain = [b - a for a, b in zip(mean, stepwise, strict=True)]
    base = fmean(mean) - worth(left[START], POND_START)
    error = stdev(gain) / math.sqrt(len(gain))
    print(f"\n{len(tried)} paths of {len(tried[0])} days")
    print(f"  mean forecast earns {base:,.0f}")
    print(f"  day by day earns {fmean(gain):+,.0f} ± {error:,.0f} more ({fmean(gain) / base:.1%})")


if __name__ == "__main__":
    main()
