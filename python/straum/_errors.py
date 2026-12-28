"""Why a call failed."""

from __future__ import annotations

from collections.abc import Generator, Iterable
from contextlib import contextmanager
from difflib import get_close_matches
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .schedule import Schedule


class StraumError(Exception):
    """Base of all errors that this package raises."""


class InputError(StraumError, ValueError):
    """The components, limits, observations or expectations do not form a valid case."""


class InfeasibleError(StraumError):
    """No schedule can keep every limit at the times when decisions can change."""


class NoSolutionError(StraumError):
    """The search ended without a verified schedule. One may still exist."""


class TimeLimitError(NoSolutionError):
    """The time limit passed before a schedule was verified."""


class GapNotReachedError(NoSolutionError):
    """A verified schedule exists, but its bound is looser than requested or missing."""

    def __init__(
        self,
        message: str,
        gap: float | None,
        upper_bound: float | None,
        schedule: Schedule[Any] | None = None,
    ) -> None:
        super().__init__(message)
        self.gap = gap
        self.upper_bound = upper_bound
        self.schedule = schedule


class NumericalError(StraumError):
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
