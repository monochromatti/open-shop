"""Names, which are given once: by the class body that something is assigned in, or as `name=`."""

from __future__ import annotations

import copy
import inspect
from typing import TYPE_CHECKING, Self

from ._errors import InputError


class Named:
    """Something with a name."""

    if not TYPE_CHECKING:  # A type checker reads `__init__`, and finds the mistake itself.

        def __new__(cls, *args: object, **arguments: object) -> Self:
            known = inspect.signature(cls.__init__).parameters
            for key in arguments:
                if key not in known and callable(getattr(cls, key, None)):
                    raise TypeError(
                        f"{key} is a setting: write {cls.__name__}(...).{key}(...) "
                        f"instead of {cls.__name__}(..., {key}=...)"
                    )
            return super().__new__(cls)

    def __init__(self, name: str | None) -> None:
        self._name = name

    def __set_name__(self, owner: type, name: str) -> None:
        """Python calls this for each attribute of a class. The first name counts."""
        if self._name is None:
            self._name = name

    @property
    def name(self) -> str:
        if self._name is None:
            raise InputError(
                f"a {type(self).__name__} has no name: assign it in the body of a Watercourse, "
                "or pass name="
            )
        return self._name

    def _with(self, **settings: object) -> Self:
        """A copy with other settings, the attributes with an underscore."""
        other = copy.copy(self)
        if unknown := [key for key in settings if not hasattr(self, f"_{key}")]:
            raise AttributeError(f"{type(self).__name__} has no setting {', '.join(unknown)}")
        vars(other).update({f"_{key}": value for key, value in settings.items()})
        return other

    def __repr__(self) -> str:
        return f"{type(self).__name__}({self._name or ''})"
