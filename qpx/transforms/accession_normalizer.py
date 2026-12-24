"""Normalize protein accessions from UniProt full format to the bare accession.

sp|P04114|APOB_HUMAN  →  P04114

Handles prefixes: sp|, tr|, CONTAM_sp|, ENTRAP_sp|, DECOY_sp|, REV__sp|, rev_sp|
Decoy, contaminant and entrapment markers are preserved, and entry names move
into a null ``pg_names`` so they are not lost.
"""

from __future__ import annotations

import contextlib
import logging
import os
import shutil
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from qpx.converters.utils import canonical_accession, uniprot_entry_name
from qpx.core.engine import scratch_connection
from qpx.core.sql import escape_path, sql_build, validate_identifier
from qpx.transforms.relayout import SORT_ORDER_FOOTER_KEY
from qpx.writers.derived import fill_group_ids

logger = logging.getLogger(__name__)

_SCALAR_ACCESSION_COLUMNS = ("anchor_protein", "protein_accession", "accession", "family")
# List column -> the struct field holding the protein (a list<string> column uses its values).
# sequence_edits[].accession is a variant id, not a protein, so it is left alone.
_LIST_ACCESSION_COLUMNS = {
    "pg_accessions": "accession",
    "protein_accessions": "accession",
    "partner_protein_accessions": "accession",
    "sequence_edits": "protein_accession",
    "pg_positions": "protein_accession",
    "peptides": "protein_name",
}
# The top-down views are left out: `proteoform_composition.protein_accession` is part of its
# identity, so rewriting it would invalidate `proteoform_id` and the prsm links; the
# top-down converters already write bare accessions.
ACCESSION_VIEWS = ("feature", "pg", "psm", "pepmap", "site", "proteoform")

# While a qpxc convert command writes a dataset it normalizes afterwards: the files whose writers
# store bare accessions as they write them, and those files once written.
_written_bare: set[Path] = set()
_wrote_bare: set[Path] = set()


def to_bare(accession: str) -> str:
    """Convert a full UniProt identifier to its bare accession.

    Only ``sp|``/``tr|`` headers whose accession is a UniProtKB accession are stripped; any other
    identifier, including other ``|``-separated database formats, is returned unchanged.

    sp|P04114|APOB_HUMAN           → P04114
    CONTAM_sp|CONTAM_P02768|...    → CONTAM_P02768
    REV__sp|P04114|APOB_HUMAN      → REV__P04114
    tr|A0A123|A0A123_HUMAN         → A0A123
    DECOY_sp|P04114|APOB_HUMAN     → DECOY_P04114
    P04114                         → P04114  (no-op)
    """
    return canonical_accession(accession)


def with_accessions(row: dict, change: Callable[[str], str]) -> dict:
    """The *row* of a view with *change* made to each accession in it."""

    def changed(member, field: str):
        if isinstance(member, str):
            return change(member)
        return {**member, field: change(member[field])} if member and member.get(field) else member

    row = dict(row)
    for column in _SCALAR_ACCESSION_COLUMNS:
        if row.get(column):
            row[column] = change(row[column])
    for column, field in _LIST_ACCESSION_COLUMNS.items():
        if row.get(column):
            row[column] = [changed(member, field) for member in row[column]]
    return row


def normalize_parquet(parquet_path: Path, output_path: Path) -> dict:
    """Strip the accessions of a QPX parquet file to bare accessions.

    The accession columns are scanned first and each distinct accession is
    transformed once. A file with nothing to change is copied (or, in place,
    left untouched); otherwise it is rewritten in bounded batches with the QPX
    Parquet encoding.

    Args:
        parquet_path: Input feature, pg, psm, pepmap, site or proteoform Parquet file.
        output_path: Where to write the normalized file.

    Returns:
        Dict with stats: {"rows", "accessions_changed", "distinct_changed", "file"}.
    """
    from qpx.transforms.protein_properties import _rewrite_view

    parquet_path, output_path = Path(parquet_path), Path(output_path)
    parquet = pq.ParquetFile(str(parquet_path))
    total_rows = parquet.metadata.num_rows
    accession_counts, accessions = _scan_accessions(parquet_path, parquet.schema_arrow)
    changes = _changes(accessions)
    n_changed = sum(count for accession, count in accession_counts.items() if accession in changes)

    if not changes:
        if output_path.resolve() != parquet_path.resolve():
            shutil.copyfile(parquet_path, output_path)
    else:
        staging = output_path.with_name(f".{output_path.name}.normalizing")
        try:
            _rewrite_view(
                parquet_path,
                staging,
                lambda table: _normalize_table(table, changes),
                _normalization_footer(parquet),
            )
            os.replace(staging, output_path)
        finally:
            staging.unlink(missing_ok=True)

    logger.info(
        "Normalized %s → %s (%d rows, %d accession changes)",
        parquet_path.name,
        output_path.name,
        total_rows,
        n_changed,
    )
    return {"rows": total_rows, "accessions_changed": n_changed, "distinct_changed": len(changes), "file": str(output_path)}


def accession_view_files(dataset_dir: Path, prefix: str) -> list[Path]:
    """The accession-bearing view files: each flat ``<prefix>.<view>.parquet``, else every part of a
    partitioned ``<view>/`` directory."""
    dataset_dir = Path(dataset_dir)
    files: list[Path] = []
    for view in ACCESSION_VIEWS:
        flat = dataset_dir / f"{prefix}.{view}.parquet"
        if flat.is_file():
            files.append(flat)
        elif (dataset_dir / view).is_dir():
            files.extend(sorted((dataset_dir / view).rglob("*.parquet")))
    return files


def normalize_dataset_accessions(dataset_dir: Path, prefix: str) -> int:
    """Strip the views a conversion wrote under *prefix* to bare accessions in place; returns the files rewritten or written bare.

    A file whose writer stored bare accessions (see :func:`written_bare`) has none left to change, so is not read.
    A partitioned view in the folder is not the conversion's, and stays as it is.
    """
    views = (Path(dataset_dir) / f"{prefix}.{view}.parquet" for view in ACCESSION_VIEWS)
    return sum(f.resolve() in _wrote_bare or bool(normalize_parquet(f, f)["distinct_changed"]) for f in views if f.is_file())


@contextlib.contextmanager
def written_bare(dataset_dir: Path, prefix: str, views: tuple[str, ...] = ACCESSION_VIEWS):
    """Let the writers of the flat *views* of a dataset store bare accessions as they write.

    For a conversion that runs :func:`normalize_dataset_accessions` on the dataset
    afterwards, and whose converter reads none of these views back: each file is
    the one that rewrite would make of it, which then finds nothing to change.
    """
    dataset_dir = Path(dataset_dir).resolve()
    _written_bare.update(dataset_dir / f"{prefix}.{view}.parquet" for view in views if view in ACCESSION_VIEWS)
    try:
        yield
    finally:
        _written_bare.clear()
        _wrote_bare.clear()


def writes_bare(path: Path) -> bool:
    """Whether the writer of *path* stores bare accessions (see :func:`written_bare`)."""
    return bool(_written_bare) and Path(path).resolve() in _written_bare


def wrote_bare(path: Path) -> None:
    """Record that the writer of *path* stored bare accessions."""
    _wrote_bare.add(Path(path).resolve())


def table_changes(table: pa.Table) -> tuple[dict[str, str], int]:
    """The accessions of *table* to change, as :func:`normalize_parquet` finds them over a file, and how many
    of the values it counts, those of the first accession column, change."""
    columns = _accession_columns(table.schema.names)
    accessions: set[str] = set()
    counted = None
    for name in columns:
        values = _accession_values(table.column(name).combine_chunks(), name)
        if values is None:
            continue
        if name == columns[0]:
            counted = values
        accessions.update(pc.call_function("unique", [values]).to_pylist())
    accessions.discard(None)
    changes = _changes(accessions)
    if not changes or counted is None:
        return changes, 0
    return changes, pc.sum(pc.is_in(counted, value_set=pa.array(list(changes), counted.type)), min_count=0).as_py()


def _changes(accessions) -> dict[str, str]:
    """Each of *accessions* that :func:`to_bare` changes, mapped to its bare accession."""
    return {accession: new for accession in accessions if accession and (new := to_bare(accession)) != accession}


def _accession_columns(names: list[str]) -> list[str]:
    """The accession columns among *names*: the scalar ones, then the lists."""
    return [
        *(name for name in _SCALAR_ACCESSION_COLUMNS if name in names),
        *(name for name in _LIST_ACCESSION_COLUMNS if name in names),
    ]


def _accession_values(values: pa.Array, name: str) -> pa.Array | None:
    """The accessions of column *name*: its values, or the members of a list column, None for another layout."""
    if name in _LIST_ACCESSION_COLUMNS:
        return _member_accessions(values, _LIST_ACCESSION_COLUMNS[name])
    return values


def _normalization_footer(parquet: pq.ParquetFile) -> dict[bytes, bytes | None]:
    """Accession rewrites invalidate accession-derived ids and accession sort orders."""
    metadata = parquet.metadata.metadata or {}
    columns = {*_SCALAR_ACCESSION_COLUMNS, *_LIST_ACCESSION_COLUMNS}
    footer: dict[bytes, bytes | None] = {}
    if set(metadata.get(b"identity_composite", b"").decode().split(",")) & columns:
        footer[b"identity_source"] = b"provided"
    if set(metadata.get(SORT_ORDER_FOOTER_KEY, b"").decode().split(",")) & columns:
        footer[SORT_ORDER_FOOTER_KEY] = None
    return footer


def _scan_accessions(path: Path, schema: pa.Schema) -> tuple[dict[str, int], set[str]]:
    """Count the first scalar accession column (else the first list column's members) and collect
    every distinct accession.

    One DuckDB query reads every accession column on the threads of the command.
    """
    columns = _accession_columns(schema.names)
    selects = [
        sql_build(
            "SELECT $values AS accession, $counted AS counted FROM read_parquet('$path')",
            values=values,
            counted=str(name == columns[0]),
            path=escape_path(path),
        )
        for name in columns
        if (values := _accession_expression(name, schema.field(name).type)) is not None
    ]
    if not selects:
        return {}, set()
    query = sql_build(
        "SELECT accession, count(*) FILTER (WHERE counted) FROM ($selects) WHERE accession IS NOT NULL GROUP BY accession",
        selects=" UNION ALL ".join(selects),
    )
    connection = scratch_connection()
    try:
        rows = connection.execute(query).fetchall()
    finally:
        connection.close()
    return {accession: count for accession, count in rows if count}, {accession for accession, _ in rows}


def _accession_expression(name: str, arrow_type: pa.DataType) -> str | None:
    """The SQL of the accessions of column *name*: its values, or the members of a list column, None for another layout."""
    column = validate_identifier(name)
    if name not in _LIST_ACCESSION_COLUMNS:
        return column
    if _is_list_of_strings(arrow_type):
        return f"unnest({column})"
    field = _LIST_ACCESSION_COLUMNS[name]
    if _is_list_of_structs_with(arrow_type, field):
        return f"unnest({column}).{validate_identifier(field)}"
    return None


def _member_accessions(column: pa.Array, field: str) -> pa.Array | None:
    """The accession strings inside an accession list column, or None for another layout."""
    if _is_list_of_strings(column.type):
        return pc.list_flatten(column)
    if _is_list_of_structs_with(column.type, field):
        return pc.list_flatten(column).field(field)
    return None


def _names_from_members(table: pa.Table) -> pa.Table:
    """Fill a null ``pg_names`` with the entry names of ``db|ACC|NAME`` members, before those are stripped."""
    index = table.schema.get_field_index("pg_names")
    names = table.column(index)
    if not names.null_count:
        return table
    field = table.schema.field(index)
    names = names.combine_chunks()
    missing = np.flatnonzero(names.is_null().to_numpy(zero_copy_only=False))
    members = table.column("pg_accessions").take(pa.array(missing)).to_pylist()
    filled = pa.array([_entry_names(row) for row in members], type=field.type)
    # Each row without names takes the entry names appended after the names already there.
    positions = np.arange(len(names))
    positions[missing] = len(names) + np.arange(len(missing))
    return table.set_column(index, field, pa.concat_arrays([names, filled]).take(pa.array(positions)))


def _entry_names(members: list[str] | None) -> list[str] | None:
    """Entry names aligned with *members*, or None unless every member has one."""
    names = [uniprot_entry_name(member) for member in members or []]
    return names if names and all(names) else None


def _normalize_table(table: pa.Table, changes: dict[str, str]) -> pa.Table:
    """Move entry names into a null ``pg_names``, then apply *changes* to scalar accession columns and accession list members of one batch.

    ``pg_group_id`` is derived again from the rewritten members.
    """
    if {"pg_names", "pg_accessions"} <= set(table.schema.names):
        if _is_list_of_strings(table.schema.field("pg_accessions").type):
            table = _names_from_members(table)
    for name in _SCALAR_ACCESSION_COLUMNS:
        if name in table.schema.names:
            index = table.schema.get_field_index(name)
            column = table.column(index)
            table = table.set_column(
                index, table.schema.field(index), pa.chunked_array([_mapped(c, changes) for c in column.chunks], column.type)
            )
    for name, field in _LIST_ACCESSION_COLUMNS.items():
        if name not in table.schema.names:
            continue
        index = table.schema.get_field_index(name)
        column = table.column(index)
        if _is_list_of_strings(column.type) or _is_list_of_structs_with(column.type, field):
            chunks = [_normalize_members(chunk, changes, field) for chunk in column.chunks]
            table = table.set_column(index, table.schema.field(index), pa.chunked_array(chunks, column.type))
    return fill_group_ids(table)


def _normalize_members(chunk: pa.Array, changes: dict[str, str], field: str) -> pa.Array:
    """Rebuild one accession list chunk with its member accessions mapped."""
    values = chunk.values
    if _is_list_of_strings(chunk.type):
        mapped = _mapped(values, changes)
    else:
        children = [
            _mapped(values.field(i), changes) if child.name == field else values.field(i) for i, child in enumerate(values.type)
        ]
        mapped = pa.StructArray.from_arrays(children, fields=list(values.type), mask=values.is_null())
    # The offsets and validity of the chunk as they are: a sliced chunk's offsets start inside its values.
    return pa.Array.from_buffers(chunk.type, len(chunk), chunk.buffers()[:2], offset=chunk.offset, children=[mapped])


def _mapped(values: pa.Array, changes: dict[str, str]) -> pa.Array:
    """Map each distinct string through *changes*, keeping unmapped values and nulls."""
    encoded = pc.call_function("dictionary_encode", [values])
    dictionary = [changes.get(value, value) for value in encoded.dictionary.to_pylist()]
    return pa.array(dictionary, type=values.type).take(encoded.indices)


def _is_list_of_strings(arrow_type: pa.DataType) -> bool:
    """Check if type is list<string> or large_list<string>."""
    if not (pa.types.is_list(arrow_type) or pa.types.is_large_list(arrow_type)):
        return False
    return pa.types.is_string(arrow_type.value_type) or pa.types.is_large_string(arrow_type.value_type)


def _is_list_of_structs_with(arrow_type: pa.DataType, field: str) -> bool:
    """Check if type is list<struct{<field>: string, ...}>."""
    if not (pa.types.is_list(arrow_type) or pa.types.is_large_list(arrow_type)):
        return False
    vt = arrow_type.value_type
    if not pa.types.is_struct(vt):
        return False
    return any(f.name == field for f in vt)
