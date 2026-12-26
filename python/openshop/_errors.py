"""Why a call failed."""


class OpenShopError(Exception):
    """Base of all errors that this package raises."""


class InputError(OpenShopError, ValueError):
    """The components, limits, forecast or state do not form a valid case."""


class InfeasibleError(OpenShopError):
    """No schedule can keep every limit at the times when decisions can change."""


class NoSolutionError(OpenShopError):
    """The search ended without a verified schedule. One may still exist."""


class TimeLimitError(NoSolutionError):
    """The time limit passed before a schedule was verified."""


class GapNotReachedError(NoSolutionError):
    """A verified schedule exists, but its bound is looser than requested."""

    def __init__(self, message: str, gap: float, upper_bound: float) -> None:
        super().__init__(message)
        self.gap = gap
        self.upper_bound = upper_bound


class NumericalError(OpenShopError):
    """An equation or a solver library failed."""
