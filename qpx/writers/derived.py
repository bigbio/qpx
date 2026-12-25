"""Flat columns derived at write time, so every converter fills them the same way."""

from __future__ import annotations

import re
from collections.abc import Callable

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.core.data.identity import derive_id
from qpx.core.scores import normalize_score_name

_QVALUE = re.compile(r"(?:^|_)q_?value$")
_NOT_PSM_LEVEL = re.compile(r"(?:^|_)(?:peptide|peptidoform|protein|pg|gg|global|precursor|lib|translated|glycan|site)(?:_|$)")


def is_psm_qvalue(name: str) -> bool:
    """``qvalue``, ``q_value``, ``psm_level_qvalue``, ``percolator_q_value``: a q-value of no higher level."""
    return bool(_QVALUE.search(name)) and not _NOT_PSM_LEVEL.search(name)


def _in_names(*names: str) -> Callable[[str], bool]:
    return frozenset(names).__contains__


# Typed column -> additional score names that fill it, normalized to snake_case (scores.md).
PSM_SCORE_COLUMNS: dict[str, Callable[[str], bool]] = {"qvalue": is_psm_qvalue}
FEATURE_SCORE_COLUMNS: dict[str, Callable[[str], bool]] = {
    "peptide_qvalue": _in_names("peptide_qvalue", "peptide_level_qvalue"),
    "precursor_qvalue": _in_names("precursor_qvalue", "qvalue", "q_value", "psm_level_qvalue"),
    "global_qvalue": _in_names("global_qvalue"),
}


def arrow_owned(values: np.ndarray) -> pa.Array:
    """*values* copied into Arrow's memory, for a column of a table to write.

    ``pa.array()`` keeps the memory of a numpy array, which only a thread that holds the GIL can free. An Arrow
    thread may be the last to free the table that ``write_dataset()`` got, after that call has returned. When Python
    is exiting by then, the thread never gets the GIL, and the process hangs or aborts (as in apache/arrow#50482).
    """
    return pa.array(values).copy_to(pa.default_cpu_memory_manager())


def _score_values(keep: np.ndarray, parents: np.ndarray, numbers: np.ndarray, rows: int) -> np.ndarray:
    """The first kept score of each row, NaN where it has none; *keep*, *parents* and *numbers* follow the entries."""
    values = np.full(rows, np.nan)
    chosen = np.flatnonzero(keep)
    if len(chosen):
        # Reversed so that the first wanted score of a row is the one left in place.
        values[parents[chosen[::-1]]] = numbers[chosen[::-1]]
    return values


def _name_flags(dictionary: list, available: dict[str, Callable[[str], bool]]) -> tuple[dict, dict]:
    """Per typed column, the distinct score names that fill it and the one a filled score is removed under.

    The appended entry stands for a null name.
    """
    names = [normalize_score_name(name) for name in dictionary]
    fills = {name: np.array([bool(wanted(normalized)) for normalized in names] + [False]) for name, wanted in available.items()}
    matches = {name: np.array([normalized == name for normalized in names] + [False]) for name in available}
    return fills, matches


def fill_score_columns(table: pa.Table, columns: dict[str, Callable[[str], bool]]) -> pa.Table:
    """Fill each null of the typed *columns* from ``additional_scores``.

    Remove a score only when its normalized name equals a present typed column's
    name and its value exactly equals that column's filled value. Aliases and
    differing values stay in the list. Preserve null lists and newly empty lists.
    """
    if "additional_scores" not in table.schema.names or not table.num_rows:
        return table
    chunks = table.column("additional_scores").chunks
    scores = chunks[0] if len(chunks) == 1 else pa.concat_arrays(chunks)
    available = {name: wanted for name, wanted in columns.items() if name in table.schema.names}
    entries = scores.flatten()
    if not available or len(entries) == 0:
        # No score fills a typed column or matches one.
        return table
    encoded = pc.call_function("dictionary_encode", [entries.field("score_name")])
    fills, matches = _name_flags(encoded.dictionary.to_pylist(), available)
    relevant = np.logical_or.reduce([*fills.values(), *matches.values()])
    if not relevant.any():
        return table
    # Only the entries under a relevant name are read further, in their order.
    indices = encoded.indices.fill_null(-1).to_numpy(zero_copy_only=False)
    chosen = np.flatnonzero(relevant[indices])
    codes = indices[chosen]
    parents = pc.call_function("list_parent_indices", [scores]).to_numpy()[chosen]
    numbers = entries.field("score_value").to_numpy(zero_copy_only=False)[chosen]
    for name, keep in fills.items():
        index = table.schema.get_field_index(name)
        derived = _score_values(keep[codes], parents, numbers.astype(np.float64), len(scores))
        typed = pa.array(derived, mask=np.isnan(derived), type=table.schema.field(index).type)
        filled = pc.call_function("coalesce", [table.column(index), typed])
        table = table.set_column(index, table.schema.field(index), filled)
    drop = np.zeros(len(chosen), dtype=bool)
    for name, match in matches.items():
        values = table.column(name).to_numpy(zero_copy_only=False)
        drop |= match[codes] & (numbers == values[parents])
    if not drop.any():
        return table
    kept = np.ones(len(entries), dtype=bool)
    kept[chosen[drop]] = False
    lengths = pc.fill_null(pc.call_function("list_value_length", [scores]), 0).to_numpy()
    counts = lengths - np.bincount(parents[drop], minlength=len(scores))
    offsets = np.zeros(len(scores) + 1, dtype=scores.offsets.type.to_pandas_dtype())
    np.cumsum(counts, out=offsets[1:])
    rebuilt = type(scores).from_arrays(
        arrow_owned(offsets), entries.filter(pa.array(kept)), type=scores.type, mask=scores.is_null()
    )
    index = table.schema.get_field_index("additional_scores")
    return table.set_column(index, table.schema.field(index), rebuilt)


# Joins the accessions of one membership into a lookup key; a membership holding it is hashed row by row.
_MEMBER_SEPARATOR = "\x1f"


def _members(entry) -> tuple[str, ...]:
    """The accessions of a ``pg_accessions`` value: strings on pg, structs on feature."""
    return tuple(member["accession"] if isinstance(member, dict) else member for member in entry)


def _row_group_ids(column: pa.ChunkedArray) -> pa.Array:
    """The group id of each row, read row by row."""
    ids: dict[tuple[str, ...], int] = {}
    values = []
    for entry in column.to_pylist():
        members = _members(entry) if entry else ()
        if members and members not in ids:
            ids[members] = derive_id([sorted(set(members))])
        values.append(ids[members] if members else None)
    return pa.array(values, type=pa.int64())


def _distinct_group_ids(column: pa.ChunkedArray) -> pa.Array | None:
    """The group id of each row, hashed once per distinct membership; None when an accession is null or holds the separator."""
    ids: dict[str, int] = {}
    parts = []
    for chunk in column.chunks:
        members = pc.list_flatten(chunk)
        if pa.types.is_struct(members.type):
            if members.null_count:
                return None
            members = pc.struct_field(members, "accession")
        if members.null_count or pc.any(pc.match_substring(members, _MEMBER_SEPARATOR)).as_py():
            return None
        lengths = pc.fill_null(pc.list_value_length(chunk), 0).to_numpy()
        offsets = np.zeros(len(chunk) + 1, dtype=np.int64)
        np.cumsum(lengths, out=offsets[1:])
        encoded = pc.dictionary_encode(
            pc.binary_join(pa.LargeListArray.from_arrays(pa.array(offsets), members), _MEMBER_SEPARATOR)
        )
        for key in encoded.dictionary.to_pylist():
            if key not in ids:
                ids[key] = derive_id([sorted(set(key.split(_MEMBER_SEPARATOR)))])
        # A row without members has no id; its empty key is never looked up.
        distinct = np.array([ids[key] for key in encoded.dictionary.to_pylist()] + [0], dtype=np.int64)
        empty = lengths == 0
        values = distinct[encoded.indices.fill_null(len(distinct) - 1).to_numpy()]
        values[empty] = 0
        parts.append(pa.array(values, mask=empty, type=pa.int64()))
    return pa.concat_arrays(parts) if parts else pa.array([], pa.int64())


def fill_group_ids(table: pa.Table) -> pa.Table:
    """Fill ``pg_group_id`` with the hash of the group's sorted members, each once; null without a membership."""
    index = table.schema.get_field_index("pg_group_id")
    if index < 0 or "pg_accessions" not in table.schema.names:
        return table
    column = table.column("pg_accessions")
    ids = _distinct_group_ids(column)
    if ids is None:
        ids = _row_group_ids(column)
    return table.set_column(index, table.schema.field(index), ids)


def fill_anchor_run(table: pa.Table) -> pa.Table:
    """Fill ``anchor_run`` with the first run of ``grouped_runs``; null for an empty or null list."""
    index = table.schema.get_field_index("anchor_run")
    if index < 0 or "grouped_runs" not in table.schema.names:
        return table
    runs = table.column("grouped_runs")
    listed = pc.if_else(pc.greater(pc.list_value_length(runs), 0), runs, pa.scalar(None, runs.type))
    first = pc.list_element(listed, 0).cast(table.schema.field(index).type)
    return table.set_column(index, table.schema.field(index), first)
