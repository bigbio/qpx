"""The intensities of MaxQuant evidence rows: per reporter channel, per SILAC label, or the LFQ intensity."""

from __future__ import annotations

from typing import NamedTuple, Optional, Sequence

import numpy as np
import pyarrow as pa

from qpx.converters.columnar import entry_lists, floats, matrix


class Quantities(NamedTuple):
    """The quantities of each row and label, and whether the row keeps each.

    *extra* holds the additional intensities of each (row, label) by slot, and
    *names* names the slots of each label.
    """

    labels: list
    kept: np.ndarray
    values: np.ndarray
    extra: np.ndarray
    names: np.ndarray
    extra_kept: np.ndarray


def _assigned(labels: Sequence[str], run_labels: list[Optional[set[str]]], runs: np.ndarray) -> np.ndarray:
    """Whether each of *labels* is assigned in each row's run: *run_labels* per run, None assigning every label."""
    per_run = [[assigned is None or label in assigned for label in labels] for assigned in run_labels]
    return np.array(per_run, dtype=bool).reshape(len(run_labels), len(labels))[runs]


def reporter_quantities(
    batch: pa.RecordBatch, channels: list[tuple[str, int]], ri_offset: int, runs: tuple[list, np.ndarray]
) -> Quantities:
    """One intensity per channel the SDRF assigns in the run, read from its plex position."""
    present = [
        (label, f"Reporter intensity {index + ri_offset}")
        for label, index in channels
        if f"Reporter intensity {index + ri_offset}" in batch.schema.names
    ]
    labels = [label for label, _ in present]
    kept = _assigned(labels, *runs)
    values = matrix([floats(batch, column) for _, column in present], batch.num_rows)
    extra = matrix(
        [floats(batch, column.replace("Reporter intensity", "Reporter intensity corrected")) for _, column in present],
        batch.num_rows,
    )[:, :, None]
    names = np.full((len(labels), 1), "reporter_intensity_corrected", dtype=object)
    # Beside a missing reporter intensity, a zero is MaxQuant's sentinel.
    extra_kept = kept[:, :, None] & ~np.isnan(extra) & ((values > 0)[:, :, None] | (extra != 0))
    return Quantities(labels, kept, values, extra, names, extra_kept)


def label_quantities(batch: pa.RecordBatch, multiplet: dict[str, str], runs: tuple[list, np.ndarray]) -> Quantities:
    """One intensity per SILAC label of *multiplet*, and each label's ratios over the lighter labels."""
    letters = list(multiplet)
    labels = [multiplet[letter] for letter in letters]
    kept = _assigned(labels, *runs)
    values = matrix([floats(batch, f"Intensity {letter}") for letter in letters], batch.num_rows)
    ratios = [
        [
            (f"Ratio {letter}/{denominator}{suffix}", f"ratio_{letter.lower()}_{denominator.lower()}{name_suffix}")
            for denominator in letters[:position]
            for suffix, name_suffix in (("", ""), (" normalized", "_normalized"))
        ]
        for position, letter in enumerate(letters)
    ]
    width = max(len(columns) for columns in ratios)
    extra = np.full((batch.num_rows, len(letters), width), np.nan)
    names = np.full((len(letters), width), None, dtype=object)
    for position, columns in enumerate(ratios):
        for slot, (column, name) in enumerate(columns):
            extra[:, position, slot] = floats(batch, column)
            names[position, slot] = name
    extra_kept = kept[:, :, None] & ~np.isnan(extra)
    return Quantities(labels, kept, values, extra, names, extra_kept)


def lfq_quantities(batch: pa.RecordBatch, intensity_column: str) -> Quantities:
    """The LFQ intensity: MaxQuant-normalised ``LFQ intensity`` when available, else the raw *intensity_column*.

    The raw intensity covers datasets quantified without the LFQ algorithm.
    """
    lfq = floats(batch, "LFQ intensity")
    labels, kept = ["LFQ"], np.ones((batch.num_rows, 1), dtype=bool)
    values = np.where(lfq > 0, lfq, floats(batch, intensity_column))[:, None]
    extra = floats(batch, "MS/MS count")[:, None, None]
    names = np.array([["spectral_count"]], dtype=object)
    return Quantities(labels, kept, values, extra, names, ~np.isnan(extra))


def intensity_columns(quantities: Quantities, types: dict[str, pa.DataType]) -> dict[str, pa.Array]:
    """The ``intensities`` and ``additional_intensities`` of the rows of *quantities*, of the *types* given."""
    labels, kept, values, extra, names, extra_kept = quantities
    label_array = np.array(labels, dtype=object)
    intensities = entry_lists(
        types["intensities"], kept, {"label": label_array, "intensity": np.where(values > 0, values, np.nan)}
    )
    additional_type = types["additional_intensities"]
    width = names.shape[1]
    nested = entry_lists(
        additional_type.value_type.field("intensities").type,
        extra_kept.reshape(-1, width),
        {
            "intensity_name": np.broadcast_to(names, extra_kept.shape).reshape(-1, width),
            "intensity_value": extra.reshape(-1, width),
        },
    )
    entries = extra_kept.any(axis=2)
    additional = entry_lists(
        additional_type, entries, {"label": label_array, "intensities": nested.filter(pa.array(entries.ravel()))}
    )
    return {"intensities": intensities, "additional_intensities": additional}
