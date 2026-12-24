"""Parquet I/O utilities: metadata reading, schema inspection, row counts."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import pyarrow as pa
import pyarrow.parquet as pq

from qpx.core.sql import literal_path, sql_build
from qpx.version import UNIQUE_DEFINITION_FOOTER_KEY, unique_definition_footer


def local_parquet_files(paths) -> list[Path]:
    """The local Parquet files of *paths*: each file, and every file of a Hive-partitioned directory."""
    files = []
    for path in map(Path, paths):
        if path.is_dir():
            files += sorted(path.rglob("*.parquet"))
        elif path.is_file():
            files.append(path)
    return files


def partition_glob(directory: str | Path) -> str:
    """The glob by which DuckDB reads the files of a Hive-partitioned *directory*."""
    return f"{literal_path(directory)}/**/*.parquet"


def footer_kind(footer: dict[bytes, bytes]) -> tuple[bytes | None, bytes | None]:
    """What a footer states once for every row of its file: the identity composite and an older definition of ``unique``."""
    return footer.get(b"identity_composite"), footer.get(UNIQUE_DEFINITION_FOOTER_KEY)


def common_footer(footers: Iterable[dict[bytes, bytes]]) -> dict[bytes, bytes]:
    """The keys that all of the *footers*, at least one, state with one value."""
    first, *others = footers
    return {key: value for key, value in first.items() if all(footer.get(key) == value for footer in others)}


def view_footers(paths) -> dict[Path, dict[bytes, bytes]]:
    """The footer of each of the local files *paths*, with ``qpx.unique_definition`` if its ``unique`` has an older definition."""
    footers = {}
    for path in local_parquet_files(paths):
        with pq.ParquetFile(path) as parquet:
            footer = parquet.metadata.metadata or {}
            footers[path] = footer | unique_definition_footer(parquet.schema_arrow.names, footer)
    return footers


def shared_footer(paths) -> dict[bytes, bytes]:
    """The footer keys that one file with the rows of the local files *paths* keeps: those they all state with one value.

    Files of another identity composite or definition of ``unique`` than the first raise, as their
    rows do not fit one file.
    """
    footers = view_footers(paths)
    if not footers:
        return {}
    first = next(iter(footers))
    for path, footer in footers.items():
        if footer_kind(footer) != footer_kind(footers[first]):
            raise ValueError(
                f"{first} and {path} have different identity composites or definitions of unique, "
                "and the footer of one file states one of each: read and write the files of each on their own"
            )
    return common_footer(footers.values())


def table_footer(table: pa.Table, paths) -> dict[bytes, bytes] | None:
    """The footer of the QPX file, none of *paths*, that ``pq.read_table()`` read *table* from; ``None`` for another table.

    A table with the metadata of one of *paths* may have the rows of them all: ``pq.read_table()`` gives the
    table of several files the metadata of the first, and leaves out a key added once rows were written.
    """
    metadata = table.schema.metadata or {}
    if b"qpx_version" not in metadata or any(metadata.items() <= footer.items() for footer in view_footers(paths).values()):
        return None
    return metadata | unique_definition_footer(table.schema.names, metadata)


def file_footers(con, files: str) -> dict[str, dict[bytes, bytes]]:
    """The footer of each of the Parquet *files* (SQL), local or on S3, by file name."""
    footers: dict[str, dict[bytes, bytes]] = {
        name: {} for (name,) in con.execute(sql_build("SELECT file FROM glob($files)", files=files)).fetchall()
    }
    keys = "SELECT file_name, key, value FROM parquet_kv_metadata($files) WHERE key <> 'ARROW:schema'::BLOB"
    for name, key, value in con.execute(sql_build(keys, files=files)).fetchall():
        footers[name][key] = value
    return footers


def read_parquet_metadata(file_path: str | Path) -> dict[str, str]:
    """Read key-value metadata from a Parquet file footer."""
    pf = pq.ParquetFile(file_path)
    meta = pf.schema_arrow.metadata or {}
    return {k.decode(): v.decode() for k, v in meta.items()}


def read_parquet_schema(file_path: str | Path) -> pa.Schema:
    """Read just the Arrow schema from a Parquet file (no data)."""
    pf = pq.ParquetFile(file_path)
    return pf.schema_arrow


def parquet_row_count(file_path: str | Path) -> int:
    """Get row count without reading data."""
    pf = pq.ParquetFile(file_path)
    return pf.metadata.num_rows
