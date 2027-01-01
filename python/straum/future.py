"""What water is worth when later days are uncertain.

```python
persistence = op.Persistence.from_archive(archive)
outlook = op.Outlook({valley.price: prices, pond.inflow: inflows}, persistence, bands=bands)
future = op.value_future(outlook, days, {pond.storage: [0, 2e5, 4e5, 8e5]}, absolute_gap=30)
today = today.expect({valley.future_income: LAKE_VALUE * lake.storage + future.tonight.value})
```

Today's case must not state a `water_value` for the pond too.

Today is planned in detail for its known prices and inflows. Each later day can have several
states. Its plan may wait until its state is known, and knows no more about the days after it
than the probabilities of their states.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Iterable, Mapping, Sequence, Set
from dataclasses import asdict, dataclass
from datetime import datetime
from itertools import pairwise, product
from typing import Self

from . import _native
from ._clock import Duration, Time, seconds
from ._errors import InputError, about
from .case import Accuracy, Case
from .expected import Column, Expected, number, points
from .quantities import SampledIncome, Storage, Transits, Volumes, from_native, samples_of

type Uncertain = Expected | tuple[Expected, ...]
"""A quantity with forecasts of its own, such as `valley.price` or `pond.inflow`.

Several that rise and fall together are a tuple, such as `(upper.inflow, lower.inflow)`. Their
courses are one after the other: `[*upper, *lower]`."""


def _course(values: Column) -> list[float]:
    if isinstance(values, (str, Mapping, Set)) or not isinstance(values, Iterable):
        raise InputError("a course is a list or column with a value for each interval of the day")
    labels = [t for t, _ in points(values) or ()]
    if labels != sorted(labels, key=_order):
        raise InputError("the times of a course are not in order")
    return [number(v) for v in values]


def _order(time: Time) -> float:
    return time.timestamp() if isinstance(time, datetime) else time


class Percentiles:
    """The forecast of a day as percentiles of each interval.

    ```python
    op.Percentiles({10: low, 50: middle, 90: high})  # Each with 24 hourly prices.
    ```

    The value of each interval is taken to reach its percentiles together with the others.
    Between two percentiles we interpolate, and beyond the outermost we continue the
    line, though not below zero if no value is negative.
    """

    def __init__(self, courses: Mapping[float, Column] | Mapping[int, Column]) -> None:
        given = sorted((number(level), _course(values)) for level, values in courses.items())
        levels = [level for level, _ in given]
        if levels and levels[-1] <= 1:
            raise InputError("percentiles go from 0 to 100, such as 10, 50 and 90")
        self._native = _native.Forecast.percentiles(
            [level / 100 for level in levels], [course for _, course in given]
        )
        self._shown = ", ".join(f"{level:g}" for level in levels)

    def __repr__(self) -> str:
        return f"Percentiles({self._shown}; {self._native.intervals()} intervals)"


class Ensemble:
    """The forecast of a day as equally probable courses.

    Members are matched between days by how high they are, so their order has no meaning.
    """

    def __init__(self, members: Iterable[Column]) -> None:
        courses = [_course(member) for member in members]
        self._native = _native.Forecast.ensemble(courses)
        self._shown = f"{len(courses)} members"

    def __repr__(self) -> str:
        return f"Ensemble({self._shown}; {self._native.intervals()} intervals)"


type Forecast = Percentiles | Ensemble
"""What is known of a quantity on one day ahead."""

type Morning[Q: Uncertain] = Mapping[Q, Sequence[tuple[Forecast, Column]]]
"""What one morning forecast for each day ahead, and what came: by quantity and day."""


@dataclass(frozen=True)
class Reliability:
    """How forecasts for a day some time ahead have compared with the outcomes."""

    error: float
    """Mean of outcome minus mean of the forecast, in the unit of the quantity. If it is
    several times `standard_error`, consider adding it to the forecasts. Errors in the
    mean cost more than errors in the probabilities."""
    standard_error: float
    """Uncertainty of `error`. The forecasts of successive mornings for a day several days
    ahead share most of their surprises, which is counted if the archive is in order."""
    spread: float
    """Standard deviation of the scores. It is near 1 if the mean over the day varies as
    much as forecast, larger if it varies more, up to about 2.3, and smaller if it varies
    less. Percentiles of single hours are taken to be reached together. If the hours vary
    separately, their mean varies less, and `spread` is below 1 although each hour is right."""


@dataclass(frozen=True, repr=False, eq=False)
class Persistence:
    """How likely a quantity that is high in its forecast stays so on the next day.

    The score of an outcome is its place in the forecast, on the scale of the normal
    distribution. Persistence is the correlation of the scores of one day with those of
    the next, and between quantities on one day. Make it with `from_archive` or `constant`.
    """

    quantities: tuple[Uncertain, ...]
    _correlations: _native.Persistence
    reliability: Mapping[Uncertain, tuple[Reliability, ...]]
    """By quantity and day ahead. Empty without an archive."""

    def __repr__(self) -> str:
        source = "from an archive" if self.reliability else "assumed"
        return f"Persistence({_listed(self.quantities)}; {source})"

    def __post_init__(self) -> None:
        single = [q for key in self.quantities for q in _members(key)]
        if not single or len(set(single)) != len(single):
            raise InputError("expected different quantities, each in one place")

    @classmethod
    def from_archive[Q: Uncertain](cls, archive: Iterable[Morning[Q]]) -> Self:
        """Learn from past forecasts and what came.

        Each morning has the forecasts for the same number of days ahead, and the mornings
        are in order. All days of one quantity need the same kind of forecast as you will
        use, because the scores depend on it. A few hundred mornings give correlations
        within about 0.05 to 0.1.
        """
        quantities: tuple[Q, ...] = ()
        mornings = []
        for k, morning in enumerate(archive):
            quantities = quantities or tuple(morning)
            with about(f"morning {k} of the archive"):
                if set(morning) != set(quantities):
                    raise InputError(f"expected {_listed(quantities)}")
                mornings.append(
                    [
                        [(f._native, _course(outcome)) for f, outcome in morning[key]]
                        for key in quantities
                    ]
                )
        with about(_listed(quantities)):
            native, found = _native.Persistence.from_archive(mornings)
        reliability: dict[Uncertain, tuple[Reliability, ...]] = {
            key: tuple(Reliability(*day) for day in days)
            for key, days in zip(quantities, found, strict=True)
        }
        return cls(quantities, native, reliability)

    @classmethod
    def constant[Q: Uncertain](
        cls,
        next_day: Mapping[Q, float],
        same_day: Mapping[tuple[Q, Q], float] | None = None,
    ) -> Self:
        """Assume persistence without an archive.

        ```python
        op.Persistence.constant(
            {valley.price: 0.6, pond.inflow: 0.9}, {(valley.price, pond.inflow): -0.3}
        )
        ```

        Args:
            next_day: Correlation of the scores of each quantity from one day to the next.
            same_day: Correlation between two quantities on one day, 0 where it is left out.
        """
        quantities = tuple(next_day)
        together: dict[tuple[Q, Q], float] = {**(same_day or {})}
        for a, b in together:
            if a == b or a not in next_day or b not in next_day:
                raise InputError(f"same_day: ({a}, {b}) are not two of {_listed(quantities)}")
            if (b, a) in together:
                raise InputError(f"same_day: ({a}, {b}) is given twice, in both orders")

        def correlation(a: Q, b: Q) -> float:
            return 1.0 if a == b else together.get((a, b), 0.0) + together.get((b, a), 0.0)

        same = [[correlation(a, b) for b in quantities] for a in quantities]
        with about(_listed(quantities)):
            native = _native.Persistence.constant([*next_day.values()], same)
        return cls(quantities, native, {})

    def same_day(self, day: int) -> list[list[float]] | None:
        """Correlations on a day, counted from 0, in the order of `quantities`. None beyond
        the archive."""
        return self._correlations.same_day(day)

    def next_day(self, day: int) -> list[list[float]] | None:
        """Correlations from a day to the next: rows for the next day, columns for this one."""
        return self._correlations.next_day(day)


def _members(key: Uncertain) -> tuple[Expected, ...]:
    given = key if isinstance(key, tuple) else (key,)
    members = tuple(q for q in given if isinstance(q, Expected))
    if not members or len(members) < len(given):
        raise InputError(f"{key!r} is not expected from outside, such as valley.price")
    return members


def _listed(quantities: Iterable[Uncertain]) -> str:
    return ", ".join(map(repr, quantities))


class Outlook:
    """States of the days ahead, and the probabilities of going from one to another.

    A state is a band of each quantity, such as the lowest third of prices with the highest
    tenth of inflows. Every day keeps the distribution of its forecast.
    """

    def __init__[Q: Uncertain](
        self,
        forecasts: Mapping[Q, Sequence[Forecast]],
        persistence: Persistence,
        *,
        bands: Mapping[Q, Sequence[float]],
    ) -> None:
        """
        Args:
            forecasts: By quantity, a forecast for each day from tomorrow on. At most four
                can be uncertain by themselves. Join inflows that rise together in a tuple.
            persistence: From an archive, whose first day ahead is tomorrow too, or assumed.
            bands: By quantity, the percentages between bands from 0 to 100. A narrow band at
                the top keeps a rare flood apart, as in `(0, 70, 90, 100)`.
        """
        self._quantities = quantities = persistence.quantities
        days_of: dict[Uncertain, Sequence[Forecast]] = {**forecasts}
        edges_of: dict[Uncertain, Sequence[float]] = {**bands}
        for given, name in ((days_of, "forecasts"), (edges_of, "bands")):
            if set(given) != set(quantities):
                raise InputError(f"{name}: expected {_listed(quantities)}, as in the persistence")
        lengths = {len(days) for days in days_of.values()}
        if len(lengths) != 1:
            raise InputError("every quantity needs a forecast for each of the same days")
        (self.days,) = lengths
        for key, days in days_of.items():
            for day, forecast in enumerate(days):
                if forecast._native.intervals() % len(_members(key)):
                    raise InputError(f"{key}, day {day}: expected as many values for each quantity")
        with about(_listed(quantities)):
            self._native = _native.Outlook(
                [[days_of[key][day]._native for key in quantities] for day in range(self.days)],
                [[edge / 100 for edge in edges_of[key]] for key in quantities],
                persistence._correlations,
            )
        self.states: int = self._native.states()
        """Number of states of each day: the product of the numbers of bands."""
        self.transitions: list[list[list[float]]] = self._native.transitions()
        """By day but the last: from each state to each state of the next day."""

    def __repr__(self) -> str:
        return f"Outlook({_listed(self._quantities)}; {self.days} days, {self.states} states)"

    def values(self, day: int, state: int) -> dict[Expected, list[float]]:
        """Course of each quantity on a day, counted from 0, in a state, for `Case.expect`."""
        if not (0 <= day < self.days and 0 <= state < self.states):
            raise InputError(f"there are {self.days} days with {self.states} states")
        found = {}
        for key, course in zip(self._quantities, self._native.courses(day, state), strict=True):
            members = _members(key)
            size = len(course) // len(members)
            for k, quantity in enumerate(members):
                found[quantity] = course[k * size : (k + 1) * size]
        return found

    def probabilities(self, day: int) -> list[float]:
        """Probability of each state on a day, seen from today."""
        if not 0 <= day < self.days:
            raise InputError(f"there are {self.days} days")
        return self._native.probabilities(day)


@dataclass(frozen=True)
class FutureValue:
    """What water is worth before and between uncertain days."""

    tonight: SampledIncome[Volumes]
    """Its `value` is to be expected as `future_income` of today."""
    later: tuple[tuple[SampledIncome[Volumes], ...], ...]
    """The same after each day but the last, by day and state."""
    incomes: tuple[tuple[Mapping[Volumes, float], ...], ...]
    """Income from the start of a day on, by day, state and volumes. It includes the value of
    the sampled water after the last day."""
    largest_gap: float
    """Largest distance of a schedule to its bound, in the currency. The value is uncertain
    by up to this amount for each day."""
    unknown_gaps: int
    """Schedules without a known gap, for lack of a bound on their time steps."""


def value_future[T: Time](
    outlook: Outlook,
    days: Sequence[Case[T]],
    volumes: Mapping[Storage, Column],
    *,
    transit: Transits | None = None,
    absolute_gap: float | None = None,
    time_limit: Duration = "60s",
    accuracy: Accuracy | None = None,
    progress: Callable[[int, int], object] | None = None,
) -> FutureValue:
    """Compute what water is worth tonight, day by day from the last.

    ```python
    def later_day(start: datetime) -> op.Case:
        return (
            valley.case(start, start + timedelta(days=1), every="1h")
            .observe({pond.level: 100.0, g1.running: 1})
            .expect({pond.water_value: 0.012})  # After the last day.
        )

    days = [later_day(tomorrow + timedelta(days=k)) for k in range(outlook.days)]
    future = op.value_future(outlook, days, {pond.storage: [0, 2e5, 4e5, 6e5, 8e5]})
    ```

    Each day is solved in each state from each combination of volumes, so the number of
    schedules is their product. The function takes most of its time when there are several
    reservoirs. Sample those that fill or empty within the days ahead. A large lake can keep
    its water value.

    Only volumes and the state connect the days. Whether a unit runs at midnight, and all
    else that is observed, is as the case of each day says.

    Args:
        days: A case for each day of the outlook, which supplies its uncertain quantities.
            Each says what water is worth after the last day. On earlier days, the computed
            value takes its place for the sampled reservoirs. Their level need not be
            observed, since the samples replace it.
        volumes: Volumes to sample of each reservoir, m³. They should span what can be
            reached, and every combination needs a feasible schedule.
        transit: `{river.storage: pond.storage}` counts water on its way with the reservoir
            that it will reach. Otherwise it keeps the water value of its river, 0 if unstated.
        absolute_gap: As in `Case.solve`, for each schedule. Take it small beside the
            differences between samples. A schedule outside it is no error: see `largest_gap`.
        time_limit: For each schedule.
        progress: Called with the numbers of finished schedules and of all.

    Raises:
        InputError: A case or the samples are invalid.
        InfeasibleError: A day has no schedule in some state from some volume, which the
            message names. Allow spill, price a limit, or change the volumes. Unlike in
            `Case.solve`, `nearest` is None: solve that day alone to see what it breaks.
        NoSolutionError: The same, without a proof that there is none.
    """
    storages = tuple(volumes)
    grid = [*product(*(sorted({number(v) for v in volumes[s]}) for s in storages))]
    with about("volumes"):
        samples = samples_of(storages, grid, transit)
    if len(days) != outlook.days or not all(isinstance(day, Case) for day in days):
        raise InputError(f"days: expected a case for each of {outlook.days} days")
    for k, (a, b) in enumerate(pairwise(days)):
        if a.end != b.start:
            raise InputError(f"day {k} ends at {a.end}, but day {k + 1} starts at {b.start}")
    # A valid level is needed to state a case, and each sample takes its place.
    middle = dict(zip(storages, grid[len(grid) // 2], strict=True))
    cases = []
    for day, known in enumerate(days):
        row = []
        for state in range(outlook.states):
            with about(f"day {day} in state {state}"):
                case = known.expect(outlook.values(day, state)).observe(middle)
                row.append(json.dumps(case._for_core()[0]))
        cases.append(row)
    tonight, later, incomes, largest_gap, unknown_gaps = _native.value_future(
        cases,
        outlook._native,
        samples,
        seconds=seconds(time_limit),
        absolute_gap=absolute_gap,
        accuracy=json.dumps(asdict(accuracy)) if accuracy is not None else None,
        progress=progress,
    )
    return FutureValue(
        tonight=from_native(tonight, storages, grid, transit),
        later=tuple(tuple(from_native(c, storages, grid, transit) for c in day) for day in later),
        incomes=tuple(
            tuple(dict(zip(grid, state, strict=True)) for state in day) for day in incomes
        ),
        largest_gap=largest_gap,
        unknown_gaps=unknown_gaps,
    )
