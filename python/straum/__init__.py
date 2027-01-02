"""Fast hydropower scheduling with nonlinear hydraulics.

A watercourse is a class of what is built. A case says what is observed, expected and
limited in some hours, and is solved:

```python
import straum as op


class Valley(op.Watercourse):
    lake = op.Reservoir(storage=(1e6, 4e6), level={1e6: 60.0, 4e6: 120.0})
    sea = op.Boundary(level=20.0)
    g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
    station = op.Plant(lake, sea, [g1])


v = Valley()
schedule = (
    v.case(start, end, every="1h")
    .observe({v.lake.level: 101.3})
    .expect({v.price: prices, v.lake.inflow: 6.0, v.lake.water_value: 0.009})
    .limit(ramp=v.station.power.rate().abs() <= 12)
    .solve()
)
schedule.select(v.price, v.station.power, v.lake.level)
```

Units: m³, m³/s, m, MW, hours, and one currency.
"""

from . import quantities
from ._clock import Duration, Time
from ._errors import (
    GapNotReachedError,
    InfeasibleError,
    InputError,
    NoSolutionError,
    NumericalError,
    SearchError,
    SearchEvent,
    StraumError,
)
from ._limits import (
    ConditionalLimit,
    Limit,
    OperatingLimit,
    PriceableLimit,
    Rule,
    at_most_one,
    wait_after_closing,
)
from ._past import Past
from .case import Accuracy, Case, Decision, Expectable, SolveResult
from .components import (
    Boundary,
    Component,
    Junction,
    Machine,
    Plant,
    Pump,
    Reserve,
    Reservoir,
    River,
    RiverJunction,
    Tunnel,
    Turbine,
)
from .expected import Column, Data, Expected, Values
from .future import (
    Ensemble,
    Forecast,
    FutureValue,
    Morning,
    Outlook,
    Percentiles,
    Persistence,
    Reliability,
    value_future,
)
from .hydraulics import (
    Channel,
    Curve,
    Delay,
    Gate,
    Hill,
    Loss,
    Orifice,
    Passage,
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
from .quantities import (
    SampledIncome,
    TerminalValue,
    by_price,
    cuts_from_incomes,
    last_week,
    minimum,
    sum,
)
from .schedule import Bound, Income, Outcome, Readable, Schedule, Violation
from .tables import Series, Table
from .watercourse import Watercourse

__all__ = [
    "Accuracy",
    "Bound",
    "Boundary",
    "Case",
    "Channel",
    "Column",
    "Component",
    "ConditionalLimit",
    "Curve",
    "Data",
    "Decision",
    "Delay",
    "Duration",
    "Ensemble",
    "Expectable",
    "Expected",
    "Forecast",
    "FutureValue",
    "GapNotReachedError",
    "Gate",
    "Hill",
    "Income",
    "InfeasibleError",
    "InputError",
    "Junction",
    "Limit",
    "Loss",
    "Machine",
    "Morning",
    "NoSolutionError",
    "NumericalError",
    "OperatingLimit",
    "Orifice",
    "Outcome",
    "Outlook",
    "Passage",
    "Past",
    "Percentiles",
    "Persistence",
    "Plant",
    "Polynomial",
    "PriceableLimit",
    "Pump",
    "PumpCurve",
    "Quadratic",
    "Rating",
    "Reach",
    "Readable",
    "Reliability",
    "Reserve",
    "Reservoir",
    "River",
    "RiverJunction",
    "Rule",
    "SampledIncome",
    "Schedule",
    "SearchError",
    "SearchEvent",
    "Section",
    "Series",
    "Sill",
    "SolveResult",
    "Spread",
    "StraumError",
    "Strickler",
    "Table",
    "TerminalValue",
    "Time",
    "Tunnel",
    "Turbine",
    "Values",
    "Violation",
    "Watercourse",
    "at_most_one",
    "by_price",
    "cuts_from_incomes",
    "last_week",
    "minimum",
    "quantities",
    "sum",
    "value_future",
    "wait_after_closing",
]
