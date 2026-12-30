"""Building Arrow batches column by column, for converters that read tables of text.

A field read from text columns is worked out once per distinct combination of
those columns and spread to the rows that share it; numbers are computed as
arrays, NaN standing for a missing value.
"""

from __future__ import annotations

from typing import Callable, Optional, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.utils import safe_float
from qpx.core.lazy_pandas import pd


def joint_codes(codes: Sequence[np.ndarray], num_rows: int) -> tuple[np.ndarray, np.ndarray]:
    """Each row's index among the distinct combinations of its *codes*, one array per key, and the first row of each.

    The combinations are in the order of their codes, as ``np.unique`` ranks them; a sorted
    factorization ranks them so while sorting only the distinct values.
    """
    combined = np.zeros(num_rows, dtype=np.int64)
    for code in codes:
        combined = pd.factorize(combined * (int(code.max(initial=0)) + 1) + code, sort=True)[0]
    first = np.empty(int(combined.max(initial=-1)) + 1, dtype=np.int64)
    # Assigned last to first, so that each combination keeps its first row.
    first[combined[::-1]] = np.arange(num_rows - 1, -1, -1)
    return combined, first


def value_codes(values: Sequence) -> np.ndarray:
    """The index of each of *values* among the distinct ones, in order of first appearance."""
    index: dict = {}
    return np.array([index.setdefault(value, len(index)) for value in values], dtype=np.int64)


def distinct_rows(batch: pa.RecordBatch, names: Sequence[str]) -> tuple[np.ndarray, list[dict]]:
    """Each row's index among the distinct value combinations of the *names* columns, and the combinations.

    A combination is a row of the batch's columns among *names*, holding the values
    pandas reads, so a function of it gives its value for every row it stands for.
    """
    columns = []
    for name in dict.fromkeys(names):
        if name in batch.schema.names:
            encoded = pc.dictionary_encode(batch.column(name), null_encoding="encode")
            columns.append((name, encoded.dictionary.to_pandas().to_numpy(), encoded.indices.to_numpy()))
    inverse, first = joint_codes([indices for _, _, indices in columns], batch.num_rows)
    return inverse, [{name: values[indices[row]] for name, values, indices in columns} for row in first]


def by_distinct(batch: pa.RecordBatch, names: Sequence[str], fn: Callable[[dict], object]) -> tuple[np.ndarray, list]:
    """*fn* of each distinct value combination of the *names* columns, and each row's combination."""
    inverse, rows = distinct_rows(batch, names)
    return inverse, [fn(row) for row in rows]


def taken(values: list, inverse: np.ndarray, kind: pa.DataType) -> pa.Array:
    """The per-combination *values* as an array of *kind*, one per row."""
    return pa.array(values, type=kind).take(pa.array(inverse))


def floats(batch: pa.RecordBatch, name: str) -> np.ndarray:
    """The *name* column as safe_float reads each value, NaN for none; all NaN when the batch lacks it."""
    if name not in batch.schema.names:
        return np.full(batch.num_rows, np.nan)
    column = batch.column(name)
    if pa.types.is_integer(column.type) or pa.types.is_floating(column.type):
        return column.cast(pa.float64(), safe=False).to_numpy(zero_copy_only=False)
    inverse, values = by_distinct(batch, [name], lambda row: safe_float(row[name]))
    return np.array(values, dtype=np.float64)[inverse]


def matrix(columns: list[np.ndarray], num_rows: int) -> np.ndarray:
    """The *columns* side by side, one row per batch row."""
    return np.column_stack(columns) if columns else np.empty((num_rows, 0))


def float_array(values: np.ndarray, kind: pa.DataType) -> pa.Array:
    """*values* as an array of *kind*, null where NaN."""
    return pa.array(values, from_pandas=True).cast(kind)


def optional_int(value) -> Optional[int]:
    """*value* as int() reads it, None for a missing one."""
    return int(value) if pd.notna(value) else None


def _scan_number(value) -> Optional[int]:
    """A scan number as int() reads it, None for a missing or unreadable one."""
    if pd.notna(value):
        try:
            return int(value)
        except (ValueError, TypeError):
            pass
    return None


def scan_lists(batch: pa.RecordBatch, name: str, kind: pa.ListType) -> pa.Array:
    """``[scan]`` for each row with a scan number, else an empty list."""
    if name not in batch.schema.names:
        numbers, valid = pa.array([], type=pa.int64()), np.zeros(batch.num_rows, dtype=bool)
    elif pa.types.is_integer(batch.column(name).type):
        column = batch.column(name)
        numbers, valid = column.drop_null(), column.is_valid().to_numpy(zero_copy_only=False)
    elif pa.types.is_floating(batch.column(name).type):
        values = batch.column(name).cast(pa.float64()).to_numpy(zero_copy_only=False)
        valid = ~np.isnan(values)
        numbers = pa.array(np.trunc(values[valid]))
    else:
        inverse, scans = by_distinct(batch, [name], lambda row: _scan_number(row[name]))
        valid = np.array([scan is not None for scan in scans], dtype=bool)[inverse]
        numbers = taken(scans, inverse, pa.int64()).drop_null()
    offsets = pa.array(np.concatenate([[0], np.cumsum(valid)]), type=pa.int32())
    return pa.ListArray.from_arrays(offsets, numbers.cast(kind.value_type), type=kind)


def entry_lists(kind: pa.ListType, keep: np.ndarray, fields: dict) -> pa.Array:
    """Per row, a struct of *kind* for each kept column of *keep*, in column order; null where none is kept.

    *fields* gives each struct field's value per (row, column) of *keep* as a 2-D
    array, per column as a 1-D array, or per kept entry, in order, as an Arrow array.
    """
    rows, columns = np.nonzero(keep)
    children = []
    for field in kind.value_type:
        values = fields[field.name]
        if isinstance(values, np.ndarray):
            values = pa.array(values[columns] if values.ndim == 1 else values[rows, columns], from_pandas=True)
        children.append(values.cast(field.type))
    counts = keep.sum(axis=1)
    entries = pa.StructArray.from_arrays(children, fields=list(kind.value_type))
    offsets = pa.array(np.concatenate([[0], np.cumsum(counts)]), type=pa.int32())
    return pa.ListArray.from_arrays(offsets, entries, type=kind, mask=pa.array(counts == 0))


def single_entry_lists(kind: pa.ListType, label: pa.Array, intensity: np.ndarray) -> pa.Array:
    """``[{label, intensity}]`` per row, the intensity null where NaN and any other field null."""
    entry = kind.value_type
    given = {"label": label.cast(entry.field("label").type), "intensity": float_array(intensity, entry.field("intensity").type)}
    entries = pa.StructArray.from_arrays(
        [given[field.name] if field.name in given else pa.nulls(len(intensity), field.type) for field in entry],
        fields=list(entry),
    )
    return pa.ListArray.from_arrays(pa.array(np.arange(len(intensity) + 1), pa.int32()), entries, type=kind)


def additional_lists(kind: pa.ListType, label: pa.Array, entries: pa.Array) -> pa.Array:
    """``[{label, intensities}]`` per row with additional intensity *entries*, null where it has none."""
    have = entries.is_valid().to_numpy(zero_copy_only=False)
    outer = kind.value_type
    structs = pa.StructArray.from_arrays(
        [label.filter(pa.array(have)).cast(outer.field("label").type), entries.filter(pa.array(have))], fields=list(outer)
    )
    offsets = pa.array(np.concatenate([[0], np.cumsum(have)]), pa.int32())
    return pa.ListArray.from_arrays(offsets, structs, type=kind, mask=pa.array(~have))


def named_entries(kind: pa.ListType, name: str, values: np.ndarray, keep: np.ndarray) -> pa.Array:
    """The additional intensity *name* of each row that *keep* marks, as a one-entry list; null for the others."""
    entries = kind.value_type.field("intensities").type
    return entry_lists(
        entries, keep[:, None], {"intensity_name": np.array([name], dtype=object), "intensity_value": values[:, None]}
    )


def schema_table(columns: dict[str, pa.Array], schema: pa.Schema, num_rows: int) -> pa.Table:
    """The *columns* on *schema*; a field without one is null.

    A null struct still holds values in its fields, as one that is not nullable must.
    """
    arrays = []
    for field in schema:
        if field.name in columns:
            arrays.append(columns[field.name])
        elif pa.types.is_struct(field.type):
            arrays.append(pa.array([None] * num_rows, field.type))
        else:
            arrays.append(pa.nulls(num_rows, field.type))
    return pa.Table.from_arrays(arrays, schema=schema)


class BatchColumns(dict):
    """The columns of a batch on *schema*, by field name, as the batch's text and number columns fill them."""

    def __init__(self, batch: pa.RecordBatch, schema: pa.Schema):
        super().__init__()
        self.batch = batch
        self.schema = schema
        self.types = {field.name: field.type for field in schema}

    def distinct(
        self, fields: Sequence[str], sources: Sequence[str], fn: Callable[[dict], tuple]
    ) -> tuple[np.ndarray, list[tuple]]:
        """Fill *fields* from the tuple *fn* gives each distinct combination of the *sources* columns.

        Returns each row's combination and the tuples, as :func:`by_distinct`.
        """
        inverse, values = by_distinct(self.batch, sources, fn)
        for position, field in enumerate(fields):
            self[field] = taken([value[position] for value in values], inverse, self.types[field])
        return inverse, values

    def add_floats(self, numbers: dict[str, np.ndarray]) -> None:
        """Fill each field of *numbers* from its values, null where NaN."""
        for field, values in numbers.items():
            self[field] = float_array(values, self.types[field])

    def table(self) -> pa.Table:
        """The batch on the schema; a field without a column is null."""
        return schema_table(self, self.schema, self.batch.num_rows)
