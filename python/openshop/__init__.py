"""Hydropower scheduling on connected watercourses.

Describe the watercourse with components, restrict it by comparing their
quantities with known data, and solve it for a forecast and a state:

```python
import openshop as op
import polars as pl

lake = op.Reservoir("Lake", storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
sea = op.Boundary("Sea", level=20.0)
g1 = op.Turbine("G1", flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
station = op.Plant("Station", lake, sea, [g1])

problem = op.Problem(
    [station],
    price=pl.col("price"),
    limits=[abs(station.power.rate()) <= 15],
    terminal_value=0.001 * lake.storage,
)
schedule = problem.solve(forecast, op.State({lake.storage: 3e6}))
schedule.select(station.power, lake.level)
```

Units: m³, m³/s, m, MW, hours, and one currency.
"""

from . import quantities
from ._data import Data, Duration, Time
from ._errors import (
    GapNotReachedError,
    InfeasibleError,
    InputError,
    NoSolutionError,
    NumericalError,
    OpenShopError,
    TimeLimitError,
)
from ._limits import Limit, Rule, at_most_one, wait_after_closing
from .components import (
    Boundary,
    Component,
    Junction,
    Plant,
    Pump,
    Reservoir,
    River,
    RiverJunction,
    Tunnel,
    Turbine,
)
from .hydraulics import (
    Channel,
    Curve,
    Gate,
    Hill,
    Loss,
    Orifice,
    Polynomial,
    PumpCurve,
    Quadratic,
    Rating,
    Reach,
    Section,
    Sill,
    Spread,
    Strickler,
)
from .problem import Accuracy, Forecast, Problem
from .quantities import minimum, sum
from .schedule import Bound, Income, Schedule
from .state import Past, State

__all__ = [
    "Accuracy",
    "Bound",
    "Boundary",
    "Channel",
    "Component",
    "Curve",
    "Data",
    "Duration",
    "Forecast",
    "GapNotReachedError",
    "Gate",
    "Hill",
    "Income",
    "InfeasibleError",
    "InputError",
    "Junction",
    "Limit",
    "Loss",
    "NoSolutionError",
    "NumericalError",
    "OpenShopError",
    "Orifice",
    "Past",
    "Plant",
    "Polynomial",
    "Problem",
    "Pump",
    "PumpCurve",
    "Quadratic",
    "Rating",
    "Reach",
    "Reservoir",
    "River",
    "RiverJunction",
    "Rule",
    "Schedule",
    "Section",
    "Sill",
    "Spread",
    "State",
    "Strickler",
    "Time",
    "TimeLimitError",
    "Tunnel",
    "Turbine",
    "at_most_one",
    "minimum",
    "quantities",
    "sum",
    "wait_after_closing",
]
