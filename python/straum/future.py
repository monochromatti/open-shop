"""What stored water is worth when the prices and inflows of later days are uncertain.

```python
persistence = op.Persistence.from_archive(archive)
outlook = op.Outlook(
    {"price": price_forecasts, "inflow": inflow_forecasts},
    persistence,
    bands={"price": (0, 33, 67, 100), "inflow": (0, 70, 90, 100)},
)
future = op.value_future(outlook, case_of, {pond.storage: [0, 2e5, 4e5, 6e5, 8e5]})
today.expect({valley.future_income: future.value}).solve()
```

Today is planned in detail for its known prices and inflows. Each later day can have several
states. Its plan may wait until its state is known, and knows no more about the days after it
than the probabilities of their states.
"""

from __future__ import annotations

import json
import math
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass
from itertools import product
from typing import Self

from . import _native
from ._clock import Duration, Time, seconds
from ._errors import InputError, about
from .case import Accuracy, Case
from .expected import Column, number
from .quantities import LeastValue, Storage, Transits, Volumes, from_native


def _course(values: Column) -> tuple[float, ...]:
    found = tuple(number(v) for v in values)
    if not found or not all(map(math.isfinite, found)):
        raise InputError("a course over a day has a finite value for each interval")
    return found


class Percentiles:
    """The forecast of a day as percentiles of each interval.

    ```python
    op.Percentiles({10: low, 50: middle, 90: high})  # Each with 24 hourly prices.
    ```

    The value of each interval is taken to reach its percentiles together with the others.
    Between two percentiles we interpolate, and beyond the outermost we continue the
    line, though not below zero if all values are positive.
    """

    def __init__(self, courses: Mapping[float, Column] | Mapping[int, Column]) -> None:
        given = sorted((float(level), _course(values)) for level, values in courses.items())
        self.courses: Mapping[float, tuple[float, ...]] = dict(given)

    def _json(self) -> dict[str, object]:
        levels = [level / 100 for level in self.courses]
        return {"kind": "percentiles", "levels": levels, "courses": [*self.courses.values()]}


class Ensemble:
    """The forecast of a day as equally probable courses.

    Members are matched between days by how high they are, so their order has no meaning.
    """

    def __init__(self, members: Iterable[Column]) -> None:
        self.members = tuple(_course(member) for member in members)

    def _json(self) -> dict[str, object]:
        return {"kind": "ensemble", "members": self.members}


type Forecast = Percentiles | Ensemble
"""What is known of a quantity on one day ahead."""

type Morning = Mapping[str, Sequence[tuple[Forecast, Column]]]
"""What one morning forecast for each day ahead, and what came: by quantity and day."""


@dataclass(frozen=True)
class Reliability:
    """How forecasts for a day some time ahead have compared with the outcomes."""

    error: float
    """Mean of outcome minus mean of the forecast, in the unit of the quantity. If it is
    several times `standard_error`, consider adding it to the forecasts. Errors in the
    mean cost more than errors in the probabilities."""
    standard_error: float
    """Uncertainty of `error`, as if the mornings were independent. Mornings that forecast
    the same days are not, and then it is larger."""
    spread: float
    """Standard deviation of the scores: 1 if the forecasts are as wide as they should be,
    more if they are too narrow, and less if they are too wide."""


class Persistence:
    """How likely a quantity that is high in its forecast stays so on the next day.

    The score of an outcome is its place in the forecast, on the scale of the normal
    distribution. Persistence is the correlation of the scores of one day with those of
    the next, and between quantities on one day.
    """

    def __init__(
        self,
        names: tuple[str, ...],
        same_day: _native.Matrices,
        next_day: _native.Matrices,
        reliability: Mapping[str, tuple[Reliability, ...]] | None = None,
    ) -> None:
        self.names = names
        self.same_day = same_day
        """By day, row and column in the order of `names`."""
        self.next_day = next_day
        """By day but the last: rows for the next day and columns for this one."""
        self.reliability = reliability or {}
        """By quantity and day ahead, if there is an archive."""
        self._repeats = False

    @classmethod
    def from_archive(cls, archive: Iterable[Morning]) -> Self:
        """Learn from past forecasts and what came.

        Each morning has the forecasts for the same number of days ahead. All days of one
        quantity need the same kind of forecast as you will use, because the scores depend
        on it. A few hundred mornings give correlations within about 0.05.
        """
        mornings = [*archive]
        if not mornings:
            raise InputError("the archive has no mornings")
        names = tuple(mornings[0])
        scores: _native.Matrices = []
        errors: dict[str, list[list[float]]] = {name: [] for name in names}
        for k, morning in enumerate(mornings):
            with about(f"morning {k} of the archive"):
                if set(morning) != set(names):
                    raise InputError(f"expected {', '.join(names)}")
                columns = []
                for name in names:
                    column = []
                    row = []
                    for forecast, outcome in morning[name]:
                        course = _course(outcome)
                        score, mean = _native.score(json.dumps(forecast._json()), [*course])
                        column.append(score)
                        row.append(math.fsum(course) / len(course) - mean)
                    columns.append(column)
                    errors[name].append(row)
                if len({len(column) for column in columns}) != 1:
                    raise InputError("the quantities have different numbers of days")
                scores.append([[*day] for day in zip(*columns, strict=True)])
        same_day, next_day = _native.persistence(scores)
        reliability = {
            name: tuple(
                _reliability([row[d] for row in errors[name]], [m[d][q] for m in scores])
                for d in range(len(same_day))
            )
            for q, name in enumerate(names)
        }
        return cls(names, same_day, next_day, reliability)

    @classmethod
    def constant(
        cls,
        next_day: Mapping[str, float],
        same_day: Mapping[tuple[str, str], float] | None = None,
    ) -> Self:
        """Assume persistence without an archive.

        ```python
        op.Persistence.constant({"price": 0.6, "inflow": 0.9}, {("price", "inflow"): -0.3})
        ```

        Args:
            next_day: Correlation of the scores of each quantity from one day to the next.
            same_day: Correlation between two quantities on one day, 0 where it is left out.
        """
        names = tuple(next_day)
        together: dict[tuple[str, str], float] = {**(same_day or {})}
        for pair in together:
            if len(set(pair)) != 2 or not set(pair) <= set(names):
                raise InputError(f"same_day: {pair} are not two of {', '.join(names)}")

        def correlation(a: str, b: str) -> float:
            return 1.0 if a == b else float(together.get((a, b)) or together.get((b, a)) or 0.0)

        same = [[correlation(a, b) for b in names] for a in names]
        step = [[next_day[a] * c for c in row] for a, row in zip(names, same, strict=True)]
        found = cls(names, [same], [step])
        found._repeats = True
        return found

    def _for(self, names: Sequence[str], days: int) -> tuple[_native.Matrices, _native.Matrices]:
        if set(names) != set(self.names):
            raise InputError(f"persistence is known for {', '.join(self.names)}")
        order = [self.names.index(name) for name in names]

        def sorted_as(matrices: _native.Matrices, count: int) -> _native.Matrices:
            given = matrices * count if self._repeats else matrices
            if len(given) < count:
                raise InputError(f"the archive has forecasts for fewer than {days} days ahead")
            return [[[m[i][j] for j in order] for i in order] for m in given[:count]]

        return sorted_as(self.same_day, days), sorted_as(self.next_day, days - 1)


def _reliability(errors: Sequence[float], scores: Sequence[float]) -> Reliability:
    count = len(errors)

    def moments(values: Sequence[float]) -> tuple[float, float]:
        mean = math.fsum(values) / count
        return mean, math.sqrt(math.fsum((v - mean) ** 2 for v in values) / (count - 1))

    error, deviation = moments(errors)
    return Reliability(error, deviation / math.sqrt(count), moments(scores)[1])


class Outlook:
    """States of the days ahead, and the probabilities of going from one to another.

    A state is a band of each quantity, such as the lowest third of prices with the highest
    tenth of inflows. Every day keeps the distribution of its forecast.
    """

    def __init__(
        self,
        forecasts: Mapping[str, Sequence[Forecast]],
        persistence: Persistence,
        *,
        bands: Mapping[str, Sequence[float]],
    ) -> None:
        """
        Args:
            forecasts: By quantity, a forecast for each day from tomorrow on. The names are
                yours. At most four quantities can be uncertain by themselves. For the inflows of
                several lakes that rise together, join their courses into one.
            persistence: From an archive, whose first day ahead is tomorrow too, or assumed.
            bands: By quantity, the percentages between bands from 0 to 100. A narrow band at
                the top keeps a rare flood apart, as in `(0, 70, 90, 100)`.
        """
        self.names = tuple(forecasts)
        lengths = {len(days) for days in forecasts.values()}
        if len(lengths) != 1 or 0 in lengths:
            raise InputError("every quantity needs a forecast for each of the same days")
        (self.days,) = lengths
        if set(bands) != set(self.names):
            raise InputError(f"bands: expected {', '.join(self.names)}")
        by_day = [[forecasts[name][day]._json() for name in self.names] for day in range(self.days)]
        self._native = _native.Outlook(
            json.dumps(by_day),
            [[edge / 100 for edge in bands[name]] for name in self.names],
            *persistence._for(self.names, self.days),
        )
        self.states: int = self._native.states()
        """Number of states of each day: the product of the numbers of bands."""
        self.initial: list[float] = self._native.initial()
        """Probability of each state tomorrow."""
        self.transitions: _native.Matrices = self._native.transitions()
        """By day but the last: from each state to each state of the next day."""

    def values(self, day: int, state: int) -> dict[str, list[float]]:
        """Course of each quantity on a day, counted from 0, in a state."""
        if not (0 <= day < self.days and 0 <= state < self.states):
            raise InputError(f"there are {self.days} days with {self.states} states")
        return dict(zip(self.names, self._native.courses(day, state), strict=True))

    def probabilities(self, day: int) -> list[float]:
        """Probability of each state on a day, seen from today."""
        found = self.initial
        for step in self.transitions[:day]:
            found = [
                math.fsum(p * row[b] for p, row in zip(found, step, strict=True))
                for b in range(self.states)
            ]
        return found


@dataclass(frozen=True)
class FutureValue:
    """What water left tonight is worth over uncertain days."""

    value: LeastValue
    """To be expected as `future_income` of today."""
    excess: Mapping[Volumes, float]
    """How far each sample lies below the cuts of `value`, by volumes."""
    later: tuple[tuple[LeastValue, ...], ...]
    """The value after each day but the last, by day and state."""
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
    case: Callable[[int, Mapping[str, list[float]]], Case[T]],
    volumes: Mapping[Storage, Sequence[float]],
    *,
    transit: Transits | None = None,
    time_limit: Duration = "60s",
    gap: float | None = None,
    absolute_gap: float | None = None,
    accuracy: Accuracy | None = None,
    progress: Callable[[int, int], object] | None = None,
) -> FutureValue:
    """Compute what water is worth tonight, day by day from the last.

    ```python
    def case_of(day: int, values: Mapping[str, list[float]]) -> op.Case:
        start = tomorrow + timedelta(days=day)
        return (
            valley.case(start, start + timedelta(days=1), every="1h")
            .observe({pond.level: 100.0, g1.running: 1})
            .expect({
                valley.price: values["price"],
                pond.inflow: values["inflow"],
                pond.water_value: 0.012,  # After the last day.
            })
        )

    future = op.value_future(outlook, case_of, {pond.storage: [0, 2e5, 4e5, 6e5, 8e5]})
    ```

    Each day is solved in each state from each combination of volumes, so the number of
    schedules is their product. The function takes most of its time when there are several
    reservoirs. Sample those that fill or empty within the days ahead. A large lake can keep
    its water value.

    Only volumes and the state connect the days. Whether a unit runs at midnight, and all
    else that is observed, is as the case of each day says.

    Args:
        case: Gives the case of a day, counted from 0, for the values of a state. Each says
            what water is worth after the last day. On earlier days, the computed value
            takes its place for the sampled reservoirs. Their observed level is
            replaced by the samples.
        volumes: Volumes to sample of each reservoir, m³. They should span what can be
            reached, and every combination needs a feasible schedule.
        transit: `{river.storage: pond.storage}` counts water on its way with the reservoir
            that it will reach. Otherwise it keeps the water value of its river.
        time_limit: For each schedule.
        gap: As in `Case.solve`, but a schedule outside it is no error. See `largest_gap`.
        absolute_gap: Prefer this one, small beside the differences between samples.
        progress: Called with the numbers of finished schedules and of all.

    Raises:
        InputError: A case or the samples are invalid.
        InfeasibleError: A day has no schedule in some state from some volume, which the
            message names. Allow spill, price a limit, or change the volumes.
        NoSolutionError: The same, without a proof that there is none.
    """
    if not volumes:
        raise InputError("volumes: sample at least one reservoir")
    storages = tuple(volumes)
    samples = [*product(*(sorted({float(v) for v in volumes[s]}) for s in storages))]
    towards = {
        river._part.name: lake._subject.parts[0].name for river, lake in (transit or {}).items()
    }
    cases = []
    for day in range(outlook.days):
        row = []
        for state in range(outlook.states):
            with about(f"day {day} in state {state}"):
                row.append(json.dumps(case(day, outlook.values(day, state))._for_core()[0]))
        cases.append(row)
    tonight, later, incomes, largest_gap, unknown_gaps = _native.value_future(
        cases,
        outlook._native,
        [s._subject.parts[0].name for s in storages],
        [[*sample] for sample in samples],
        towards,
        seconds=seconds(time_limit),
        gap=gap,
        absolute_gap=absolute_gap,
        accuracy=json.dumps(asdict(accuracy)) if accuracy is not None else None,
        progress=progress,
    )
    return FutureValue(
        value=from_native(tonight, storages, transit),
        excess=dict(zip(samples, tonight[1], strict=True)),
        later=tuple(tuple(from_native(c, storages, transit) for c in day) for day in later),
        incomes=tuple(
            tuple(dict(zip(samples, state, strict=True)) for state in day) for day in incomes
        ),
        largest_gap=largest_gap,
        unknown_gaps=unknown_gaps,
    )
