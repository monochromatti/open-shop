"""Names, which are given once: by the class body that something is assigned in, or as `name=`."""

from __future__ import annotations

from ._errors import InputError


class Named:
    """Something with a name."""

    def __init__(self, name: str | None) -> None:
        self._name = name

    @property
    def name(self) -> str:
        if self._name is None:
            raise InputError(
                f"a {type(self).__name__} has no name: assign it in the body of a Watercourse, "
                "or pass name="
            )
        return self._name

    def __repr__(self) -> str:
        return f"{type(self).__name__}({self._name or ''})"
