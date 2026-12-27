"""Results as plain Python data, which any library for arrays or tables accepts."""

from __future__ import annotations

import html
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from datetime import datetime
from itertools import zip_longest
from typing import overload

from ._clock import Time


@dataclass(frozen=True, repr=False)
class Series[T: Time = datetime](Sequence[float]):
    """Numbers over time. It works wherever a sequence of numbers does.

    ```python
    max(series), series[0], numpy.asarray(series), list(zip(series.times, series))
    ```

    Another case takes it as it is. As the keys of a mapping, the two hours that a clock
    repeats in autumn are equal, so one of them would be lost.
    """

    times: tuple[T, ...]
    """The moment of each value, or the beginning of the window that it is for."""
    ends: tuple[T, ...]
    """The end of each window. A value at a moment has the same time here."""
    values: tuple[float, ...]

    def __len__(self) -> int:
        return len(self.values)

    @overload
    def __getitem__(self, index: int) -> float: ...
    @overload
    def __getitem__(self, index: slice) -> Series[T]: ...
    def __getitem__(self, index: int | slice) -> float | Series[T]:
        if isinstance(index, slice):
            return Series(self.times[index], self.ends[index], self.values[index])
        return self.values[index]

    def __iter__(self) -> Iterator[float]:
        return iter(self.values)

    def __repr__(self) -> str:
        shown = [_cell(v) for v in self.values[:4]] + ["…"] * (len(self) > 4)
        return f"Series([{', '.join(shown)}], {len(self)} values)"

    def __str__(self) -> str:
        return repr(Table({"time": self.times, "value": self.values}))


type Cell = datetime | float | None


class Table(dict[str, Sequence[Cell]]):
    """Columns by name: a `dict` that prints as a table.

    `polars.DataFrame(table)` and `pandas.DataFrame(table)` take it as it is.
    """

    def _text(self) -> tuple[list[str], list[tuple[str, ...]]]:
        """Header and rows as text. Long tables leave out the middle."""
        length = max(map(len, self.values()), default=0)
        shown = list(range(length)) if length <= 12 else [*range(5), -1, *range(length - 5, length)]
        columns = [["…" if k < 0 else _cell(column[k]) for k in shown] for column in self.values()]
        return list(self), list(zip_longest(*columns, fillvalue=""))

    def __repr__(self) -> str:
        header, rows = self._text()
        widths = [max(map(len, column)) for column in zip(header, *rows, strict=True)]
        lines = [header, *rows]
        return "\n".join(
            "  ".join(text.rjust(width) for text, width in zip(line, widths, strict=True))
            for line in lines
        )

    def _repr_html_(self) -> str:
        header, rows = self._text()
        head = "".join(f"<th>{html.escape(name)}</th>" for name in header)
        body = "".join(
            f"<tr>{''.join(f'<td>{html.escape(text)}</td>' for text in row)}</tr>" for row in rows
        )
        return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def _cell(value: Cell) -> str:
    if value is None:
        return "-"
    return f"{value:.6g}" if isinstance(value, (int, float)) else f"{value:%Y-%m-%d %H:%M}"
