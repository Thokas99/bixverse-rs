"""Per-cell label vectors to groups, codes and text, vectorised in polars.

Python work scales with the number of distinct labels, never with the number
of cells.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np
import polars as pl
from beartype import beartype


@beartype
def split_by_label(
    labels: pl.Series, *, sort: bool = False
) -> tuple[list[object], list[np.ndarray]]:
    """Distinct labels and the 0-based positions holding each.

    Null is a level of its own.

    Args:
        labels: One label per position.
        sort: Sort the levels. `False` keeps the order of first appearance.

    Returns:
        The levels and one ascending `uint32` position array per level.
    """
    split = (
        labels.to_frame("label")
        .with_row_index("idx")
        .group_by("label", maintain_order=True)
        .agg("idx")
    )
    if sort:
        split = split.sort("label")
    return split["label"].to_list(), [idx.to_numpy() for idx in split["idx"]]


@beartype
def codes_to_labels(codes: np.ndarray, levels: Sequence[str | None]) -> pl.Series:
    """Labels of 0-based codes.

    Args:
        codes: Integer codes into `levels`; negative codes become null.
        levels: The labels.

    Returns:
        A string Series, one entry per code.
    """
    idx = pl.Series(codes, dtype=pl.Int64)
    idx = pl.select(pl.when(idx >= 0).then(idx)).to_series()
    return pl.Series(levels, dtype=pl.String).gather(idx)


@beartype
def label_codes(labels: pl.Series, levels: Sequence[str] | pl.Series) -> np.ndarray:
    """0-based position of each label in `levels`.

    Args:
        labels: One string label per position.
        levels: The distinct labels.

    Returns:
        `int64` codes, `-1` for a null or a label not in `levels`.
    """
    old = (
        levels
        if isinstance(levels, pl.Series)
        else pl.Series(list(levels), dtype=pl.String)
    )
    return labels.replace_strict(
        old,
        pl.int_range(old.len(), eager=True),
        default=-1,
        return_dtype=pl.Int64,
    ).to_numpy()


@beartype
def format_labels(values: pl.Series, fmt: Callable[[object], str]) -> pl.Series:
    """Values as text, `fmt` applied once per distinct value. Nulls stay null.

    Args:
        values: The values.
        fmt: Python value to its label.

    Returns:
        A string Series.
    """
    uniq = values.drop_nulls().unique()
    return values.replace_strict(
        uniq,
        [fmt(v) for v in uniq.to_list()],
        default=None,
        return_dtype=pl.String,
    )
