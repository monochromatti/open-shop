"""Why a call failed."""

from __future__ import annotations

from collections.abc import Generator, Iterable
from contextlib import contextmanager
from dataclasses import dataclass
from difflib import get_close_matches
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from . import _native
    from .schedule import Schedule


class StraumError(Exception):
    """Base of all errors that this package raises."""


class InputError(StraumError, ValueError):
    """The components, limits, observations or expectations do not form a valid case."""


@dataclass(frozen=True)
class SearchEvent:
    """One finished step of a search. As a string it is one line.

    Its hours count from the start of the case, and totals are given as means.
    """

    elapsed: float
    """Seconds since the search began."""
    step: str
    """`warm start`, `dispatch` of one plan, or `refinement` of the best."""
    objective: float | None
    """What the schedule of this step earns, or None if the step found none."""
    verified: bool
    """Whether that schedule keeps every limit."""
    text: str

    def __str__(self) -> str:
        return self.text


class SearchError(StraumError):
    """A search that found no schedule, and what it leaves behind.

    The hours in the message count from the start of the case, and totals are given
    as means. The violations of `nearest` have times and units of the case.
    """

    def __init__(
        self,
        message: str,
        nearest: Schedule[Any] | None = None,
        upper_bound: float | None = None,
        out_of_time: bool = False,
        log: Iterable[_native.Event] = (),
    ) -> None:
        super().__init__(message)
        self.nearest = nearest
        """The attempt that broke its limits the least. Its `violations` are a clue to
        what stands in the way, not a proof."""
        self.upper_bound = upper_bound
        """No schedule on the same time steps earns more, if known."""
        self.out_of_time = out_of_time
        """Whether the search used all of its time, so that more could help."""
        self.log = tuple(SearchEvent(*event) for event in log)
        """The steps of the search."""

    def __reduce__(self) -> tuple[Any, ...]:
        """Another process gets the error without `nearest`, which holds native data."""
        return type(self), (str(self), None, self.upper_bound, self.out_of_time), {"log": self.log}


class InfeasibleError(SearchError):
    """Proven: no schedule on the time steps of the case can keep every limit.

    Relax a limit, or divide the intervals."""


class NoSolutionError(SearchError):
    """The search ended without a verified schedule. One may still exist."""


class GapNotReachedError(StraumError):
    """The search found a verified schedule, but did not show it to be within the gap."""

    def __init__(self, message: str, schedule: Schedule[Any]) -> None:
        super().__init__(message)
        self.schedule = schedule
        """With its `bound`, or None if there is no upper bound, and `log`."""


class NumericalError(SearchError):
    """An equation or a solver library failed."""


@contextmanager
def about(name: object) -> Generator[None]:
    """Say which object an error concerns."""
    try:
        yield
    except InputError as error:
        raise InputError(f"{name}: {error}") from None


def choices(given: str, valid: Iterable[str]) -> str:
    """What could have been meant, for the end of a message."""
    known = list(valid)
    near = get_close_matches(given, known, 1)
    hint = f"did you mean {near[0]}? " if near else ""
    shown = ", ".join(known[:20]) + (", ..." if len(known) > 20 else "")
    return f"{hint}There are: {shown}" if known else "there are none"
