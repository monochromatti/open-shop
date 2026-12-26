"""Hydropower scheduling on connected watercourses.

Describe the watercourse as a class, and solve it for a forecast and a state:

```python
import openshop as op


class Valley(op.Watercourse):
    spot = op.Input()

    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
    station = op.Plant(lake, sea, [g1])

    price = spot
    terminal_value = 0.001 * lake.storage
    ramp = abs(station.power.rate()) <= 15


valley = Valley()
forecast = op.Forecast(times, {valley.spot: prices, valley.lake.inflow: 6.0})
schedule = valley.solve(forecast, {valley.lake.storage: 3e6})
schedule.select(valley.station.power, valley.lake.level)
```

Units: m³, m³/s, m, MW, hours, and one currency.
"""

from . import quantities
from ._clock import Duration, Time, times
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
    Reserve,
    Reservoir,
    River,
    RiverJunction,
    Tunnel,
    Turbine,
)
from .forecast import Forecast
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
from .inputs import Column, Data, Input, Known, Values
from .quantities import by_price, last_week, minimum, sum
from .schedule import Bound, Income, Outcome, Schedule
from .state import Past, State
from .tables import Series, Table
from .watercourse import Accuracy, Watercourse

__all__ = [
    "Accuracy",
    "Bound",
    "Boundary",
    "Channel",
    "Column",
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
    "Input",
    "InputError",
    "Junction",
    "Known",
    "Limit",
    "Loss",
    "NoSolutionError",
    "NumericalError",
    "OpenShopError",
    "Orifice",
    "Outcome",
    "Past",
    "Plant",
    "Polynomial",
    "Pump",
    "PumpCurve",
    "Quadratic",
    "Rating",
    "Reach",
    "Reserve",
    "Reservoir",
    "River",
    "RiverJunction",
    "Rule",
    "Schedule",
    "Section",
    "Series",
    "Sill",
    "Spread",
    "State",
    "Strickler",
    "Table",
    "Time",
    "TimeLimitError",
    "Tunnel",
    "Turbine",
    "Values",
    "Watercourse",
    "at_most_one",
    "by_price",
    "last_week",
    "minimum",
    "quantities",
    "sum",
    "times",
    "wait_after_closing",
]
