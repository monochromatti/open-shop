"""The serialized form in which the core reads a case."""

from collections.abc import Mapping, Sequence

type Json = float | str | bool | Sequence[Json] | Mapping[str, Json] | None
