"""Shared base adapter for DIA-NN converters.

Provides common data-loading helpers used by both
:class:`DiannFeatureAdapter` and :class:`DiannPgAdapter`.
"""

from __future__ import annotations

import collections
import logging
import os
import shutil
import tempfile
from abc import ABC
from functools import cache
from typing import Iterator

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from qpx.converters.base import BaseConverter
from qpx.converters.channel_labels import normalize_label, read_sdrf_labels
from qpx.core.engine import TempFile, memory_limit_bytes, set_command_resources
from qpx.core.lazy_pandas import pd
from qpx.core.memory import DUCKDB_FLOOR, MemoryLimit, active_limit, megabytes
from qpx.core.query import _escape_sql_string
from qpx.core.sql import escape_path, sql_build, validate_identifier
from qpx.writers.parallel_parquet import parquet_writer

logger = logging.getLogger(__name__)


@cache
def _plexdia_channels() -> dict[str, tuple[str, float]]:
    """DIA-NN channel name and mass offset of each canonical plexDIA label (MTRAQ4 -> "4", SILAC heavy -> "H").

    From the sdrf-pipelines registry that builds DIA-NN's --channels, imported only for a report
    with channels: importing it imports every sdrf-pipelines converter, 0.1 s.
    """
    from sdrf_pipelines.converters.diann.constants import PLEXDIA_REGISTRY

    return {
        label: (channel["channel_name"], channel["masses"][0])
        for registry in PLEXDIA_REGISTRY.values()
        for label, channel in registry["channels"].items()
    }


# Report rows per conversion batch of runs. The feature step of a 5.4 M-row
# DIA-NN 2.5 report peaks at 4.3 GB with it, against 6.9 GB in one batch.
BATCH_ROWS = 1_000_000

# Bytes of DuckDB's memory per report row of a batch. A batch takes about 3.5 KB per report
# row at its peak, being written while the next one is assembled, so the batches under a
# DuckDB memory below 15GB take about a quarter of it beside it.
_LIMIT_BYTES_PER_BATCH_ROW = 15_000


def report_batch_rows(memory_limit: str | None) -> int:
    """Report rows per batch: :data:`BATCH_ROWS`, or fewer under a *memory_limit* below 15GB.

    Fewer rows are rounded down to one of four steps per power of two. DuckDB's share of a
    --max-memory follows the memory the process holds at the start, which differs a little
    between runs; the steps keep such a difference from moving the batches of runs, and with
    them the order of the feature rows, unless the share lies at a step.
    """
    if memory_limit is None:
        return BATCH_ROWS
    rows = memory_limit_bytes(memory_limit) // _LIMIT_BYTES_PER_BATCH_ROW
    if rows >= BATCH_ROWS:
        return BATCH_ROWS
    step = 1 << max(rows.bit_length() - 3, 0)
    return rows - rows % step


# Rows per row group of a report's temporary Parquet copy, DuckDB's own row group size.
_COPY_ROW_GROUP_ROWS = 122_880

# Memory a DIA-NN command holds under --max-memory beside the process's baseline and DuckDB,
# from runs with 256MiB for DuckDB on two threads, 168MB at the start. Converting, with one
# batch written while the next is assembled, the last row group's rows queued and the
# precursors looked up: a fixed part, a part per report row of the largest batch and one per
# precursor. PXD040205, PXD002952, PXD071205, PXD022589, PXD046444, a report of 270 runs of at
# most 5 thousand rows and PXD071205 with a tenth of its rows peaked at 0.95, 1.42, 1.57, 1.56,
# 1.82, 0.83 and 1.01 GB, 0 to 15% below these.
_CONVERSION_BYTES = 320_000_000
_CONVERSION_BYTES_PER_BATCH_ROW = 3_500
_CONVERSION_BYTES_PER_PRECURSOR = 600

# Building the MuData view: a fixed part, a part per report row and one per precursor. The
# same reports peaked at 0.73, 1.76, 2.16, 1.07, 1.80, 0.81 and 0.95 GB, 0 to 11% below these.
_MUDATA_BYTES = 175_000_000
_MUDATA_BYTES_PER_ROW = 190
_MUDATA_BYTES_PER_PRECURSOR = 1_300

# The pg view loads the --pg-matrix-path whole, beside the fixed part of the conversion: pandas holds
# about three bytes per byte of it. Matrices of 75 and 224 MB, of 380 runs with a fifth of the values
# missing, added 225 and 711 MB to the peak of a small report's conversion, 3.0 and 3.2 bytes per byte.
_PG_MATRIX_BYTES_PER_BYTE = 3.5

# Copying a Parquet report by row group holds about twice its largest group, uncompressed, and
# keeps about a quarter of that: groups of 1.07, 1.07, 1.07, 0.54 and 0.20 GB (PXD002952, PXD071205,
# PXD046444, PXD022589, PXD040205) took 1.89, 1.92, 1.87, 1.13 and 0.48 GB, and PXD002952 kept 0.48 GB.
_GROUP_COPY_BYTES = 100_000_000
_GROUP_COPY_BYTES_PER_BYTE = 2

# Threads that copy a gzipped report: DuckDB decompresses it on one thread, which four keep
# busy, and every further thread only holds more rows (PXD036609 ten times over: 2.3 s and
# 1.2 GiB on four threads, 2.4 s and 2.8 GiB on 24).
_GZIP_COPY_THREADS = 4

# Names, text even when every value of a column is digits (runs 13 and 3, a custom FASTA's numeric ids).
_TEXT_COLUMNS = ("Run", "Protein.Group", "Protein.Ids", "Protein.Names", "Genes")


def copy_report(conn: duckdb.DuckDBPyConnection, path: str, by_column: bool = False) -> TempFile | None:
    """Copy a DIA-NN report that DuckDB would scan slowly to a temporary Parquet file; returns it, or ``None``.

    A view over a TSV (or gzipped TSV) report would parse the text again for every
    query. A Parquet report is read in place, DuckDB scanning only the columns and row
    groups a query needs, unless its row groups are larger than four of the copy's:
    DuckDB scans a file one row group per thread, and DIA-NN writes its report in row
    groups of millions of rows whose column chunks are one page each, so every batch of
    runs would decode the whole report on a few threads, holding the columns of each
    group whole. The copy, in *conn*'s ``temp_directory``, keeps the report's rows in
    order and their values; the caller removes it.
    """
    is_parquet = path.endswith(".parquet")
    if is_parquet:
        metadata = pq.read_metadata(path)
        if all(metadata.row_group(i).num_rows <= 4 * _COPY_ROW_GROUP_ROWS for i in range(metadata.num_row_groups)):
            return None
    copy = TempFile.create(conn, "qpx_diann_report_", ".parquet")
    try:
        if is_parquet:
            _copy_parquet(path, copy.path, by_column)
        else:
            _copy_tsv(conn, path, copy.path)
    except BaseException:
        copy.remove()
        raise
    logger.info("DIA-NN report copied to %s", copy.path)
    return copy


def _copy_tsv(conn: duckdb.DuckDBPyConnection, path: str, copy: str) -> None:
    """Write the TSV (or gzipped TSV) report *path* to *copy* in its order, a gzipped one on at most :data:`_GZIP_COPY_THREADS` threads."""
    threads = conn.execute("SELECT current_setting('threads')").fetchone()[0]
    capped = path.endswith(".gz") and threads > _GZIP_COPY_THREADS
    if capped:
        conn.execute(sql_build("SET threads=$val", val=str(_GZIP_COPY_THREADS)))
    try:
        source = sql_build(
            "read_csv_auto('$path', delim='\t', header=true, auto_detect=true, null_padding=true", path=escape_path(path)
        )
        columns = {row[0] for row in conn.execute(sql_build("DESCRIBE SELECT * FROM $source)", source=source)).fetchall()}
        text = [f"'{column}': 'VARCHAR'" for column in _TEXT_COLUMNS if column in columns]
        if text:
            source += f", types={{{', '.join(text)}}}"
        conn.execute(
            sql_build(
                "COPY (SELECT * FROM $source)) TO '$copy' (FORMAT parquet, PRESERVE_ORDER true)",
                source=source,
                copy=_escape_sql_string(copy),
            )
        )
    finally:
        if capped:
            conn.execute(sql_build("SET threads=$val", val=str(threads)))


def _copy_parquet(path: str, copy: str, by_column: bool) -> None:
    """Write the Parquet file *path* to *copy* in row groups of :data:`_COPY_ROW_GROUP_ROWS` rows.

    pyarrow decodes a column chunk whole, and DIA-NN writes a row group's chunks as one page
    each, so reading a row group of millions of rows at once holds all of it. A copy
    *by_column* holds a column of it at a time instead (see :func:`_copy_by_column`): for
    PXD002952, with row groups of 2.4 million rows, 0.74 GiB in 3.0 s rather than 1.95 GiB in 0.9 s.

    Only the string columns are dictionary-encoded: the numbers of a report are mostly
    distinct, so their dictionaries would be built to be dropped, and their plain pages
    are smaller and scan faster (PXD071205: a 952 rather than 1139 MB copy, written in
    0.9 rather than 1.4 s, and the conversion 0.7 s faster).
    """
    with pq.ParquetFile(path) as report:
        schema = report.schema_arrow
        strings = [
            field.name
            for field in schema
            if pa.types.is_string(field.type) or pa.types.is_large_string(field.type) or pa.types.is_dictionary(field.type)
        ]
        writer = parquet_writer(copy, schema, use_dictionary=strings)
        try:
            if by_column:
                for group in range(report.num_row_groups):
                    _copy_by_column(report, group, writer, os.path.dirname(copy))
            else:
                for batch in report.iter_batches(batch_size=_COPY_ROW_GROUP_ROWS):
                    writer.write_table(pa.Table.from_batches([batch]), row_group_size=_COPY_ROW_GROUP_ROWS)
        finally:
            writer.close()


def _copy_by_column(report: pq.ParquetFile, group: int, writer: pq.ParquetWriter, folder: str) -> None:
    """Write row group *group* of *report* with *writer*, decoding one column of it at a time.

    Each column goes to an Arrow file in a new folder in *folder*, in slices of the copy's row
    groups, and the copy's row groups are then read from those files and the folder removed.
    """
    schema = report.schema_arrow
    rows = report.metadata.row_group(group).num_rows
    folder = tempfile.mkdtemp(dir=folder)
    try:
        parts = []
        for index, field in enumerate(schema):
            column = report.read_row_group(group, columns=[field.name], use_threads=False).column(0)
            parts.append(os.path.join(folder, f"{index}.arrow"))
            with pa.OSFile(parts[-1], "wb") as sink, pa.ipc.new_file(sink, pa.schema([field])) as slices:
                for start in range(0, rows, _COPY_ROW_GROUP_ROWS):
                    slices.write_batch(
                        pa.record_batch([column.slice(start, _COPY_ROW_GROUP_ROWS).combine_chunks()], schema=pa.schema([field]))
                    )
            del column
        sources = [pa.OSFile(part) for part in parts]
        try:
            readers = [pa.ipc.open_file(source) for source in sources]
            for k in range(readers[0].num_record_batches):
                columns = [reader.get_batch(k).column(0) for reader in readers]
                writer.write_table(pa.Table.from_arrays(columns, schema=schema), row_group_size=_COPY_ROW_GROUP_ROWS)
        finally:
            for source in sources:
                source.close()
    finally:
        shutil.rmtree(folder)


def _column_chunks(report: str, column: str) -> Iterator[pa.ChunkedArray]:
    """The values of *column* of the Parquet *report*, a row group at a time, dictionary-encoded.

    DIA-NN writes a row group's column as one plain page, which pyarrow decodes whole: about
    120 MiB for a row group of 2.4 million rows.
    """
    with pq.ParquetFile(report, read_dictionary=[column]) as parquet:
        for group in range(parquet.num_row_groups):
            yield parquet.read_row_group(group, columns=[column], use_threads=False).column(0)


def _precursor_count(report: str) -> int:
    """The number of precursors in the Parquet *report*.

    Counted from the Precursor.Id values, which the dictionaries of its row groups hold, or in a
    report without that column from the pairs of modified sequence and charge that the conversion
    registers precursors by (see BaseConverter._register_precursors), as many and slower to read.
    """
    if "Precursor.Id" in pq.read_schema(report).names:
        ids: set[str] = set()
        for column in _column_chunks(report, "Precursor.Id"):
            for chunk in column.chunks:
                ids.update(chunk.dictionary.to_pylist())
        return len(ids)
    key = ["Modified.Sequence", "Precursor.Charge"]
    pairs: set[tuple[str, int]] = set()
    with pq.ParquetFile(report, read_dictionary=key[:1]) as parquet:
        for group in range(parquet.num_row_groups):
            table = parquet.read_row_group(group, columns=key, use_threads=False)
            distinct = table.group_by(key, use_threads=False).aggregate([])
            pairs.update(zip(*(distinct.column(name).to_pylist() for name in key)))
    return len(pairs)


def _largest_batch(runs: collections.Counter, batch_rows: int) -> int:
    """The most report rows a batch of *runs* can hold with *batch_rows* (see BaseDiannAdapter._run_batches).

    A batch takes runs until it holds *batch_rows*: runs smaller than that, fewer rows in all,
    and the run that fills it.
    """
    small = sum(count for count in runs.values() if count < batch_rows)
    return max(runs.values(), default=0) + min(batch_rows - 1, small)


def _group_copy_bytes(report: str) -> int:
    """The memory that copying the Parquet *report* by row group holds, or 0 when it is read in place (see copy_report)."""
    metadata = pq.read_metadata(report)
    groups = [metadata.row_group(i) for i in range(metadata.num_row_groups)]
    if all(group.num_rows <= 4 * _COPY_ROW_GROUP_ROWS for group in groups):
        return 0
    return _GROUP_COPY_BYTES + _GROUP_COPY_BYTES_PER_BYTE * max(group.total_byte_size for group in groups)


def fit_to_limit(report: str, limit: MemoryLimit, matrix_bytes: int = 0) -> tuple[str, int, bool]:
    """DuckDB's memory limit and threads for converting the Parquet *report* (or copy) under *limit*, and whether to copy it by column.

    Raises MemoryLimitExceeded, with the limit the report needs, when the estimate of the
    command's peak with DuckDB at its floor passes the limit less its reserve. Batches hold
    more rows with more memory for DuckDB (see :func:`report_batch_rows`), so DuckDB gets the
    most that the estimate, its batches and the MuData view included, leaves. The connections
    the command opens after this get the same. A report copied by row group, faster than by
    column, leaves DuckDB less, for the memory the copy keeps. A pg matrix of *matrix_bytes*
    is held while the pg view converts, after the features.
    """
    runs: collections.Counter = collections.Counter()
    precursors = 0
    matrix = int(_PG_MATRIX_BYTES_PER_BYTE * matrix_bytes)

    def conversion(share: int) -> int:
        batch = _largest_batch(runs, report_batch_rows(f"{share}B"))
        return _CONVERSION_BYTES + _CONVERSION_BYTES_PER_BATCH_ROW * batch + _CONVERSION_BYTES_PER_PRECURSOR * precursors

    def converting(share: int) -> int:
        return max(conversion(share), _CONVERSION_BYTES + matrix)

    def peak(share: int) -> int:
        return share + max(converting(share), mudata)

    # Reading the report's columns takes less than converting it, but may pass a limit too low for both.
    with limit.deferred():
        for column in _column_chunks(report, "Run"):
            values, counts = column.value_counts().flatten()
            runs.update(dict(zip(values.to_pylist(), counts.to_pylist())))
        precursors = _precursor_count(report)
        mudata = (
            _MUDATA_BYTES + _MUDATA_BYTES_PER_ROW * runs.total() + _MUDATA_BYTES_PER_PRECURSOR * precursors if limit.mudata else 0
        )
        limit.require(peak(DUCKDB_FLOOR), without=DUCKDB_FLOOR + converting(DUCKDB_FLOOR))
    held = limit.held()
    copy = _group_copy_bytes(report)
    by_column = copy > 0 and max(copy, peak(DUCKDB_FLOOR) + copy // 4) > held
    if copy and not by_column:
        held -= copy // 4
    low = limit.share(peak, held)
    threads = limit.duckdb_threads(low)
    set_command_resources(f"{low}B", threads)
    logger.info(
        "Under --max-memory %s, DuckDB gets %s on %d threads for the report%s",
        limit.text,
        megabytes(low),
        threads,
        ", copied by column" if by_column else "",
    )
    return f"{low}B", threads, by_column


def decoy_protein_group_sql(pg_expr: str, decoy_expr: str) -> str:
    """SQL for a report row's ``;``-separated protein group, ``DECOY_``-prefixed on decoy rows.

    DIA-NN ``--report-decoys`` reports a decoy precursor under its target's
    protein group and flags it only in ``Decoy``. Prefixing every accession gives
    the decoy rows their own pg group and links their features to it, not to the
    target group.
    """
    prefixed = (
        f"array_to_string(list_transform(list_filter(string_split({pg_expr}, ';'), lambda x: trim(x) <> ''), "
        "lambda x: 'DECOY_' || regexp_replace(trim(x), '^(?:sp|tr)\\|([^|]+)(?:\\|.*)?$', '\\1')), ';')"
    )
    return f"CASE WHEN CAST({decoy_expr} AS BOOLEAN) THEN {prefixed} ELSE {pg_expr} END"


def _populated_channel_values(raw_channels: list[object], channel_col: str) -> list[object]:
    """Return non-empty channel values, rejecting partially missing labels."""
    populated = [channel for channel in raw_channels if channel is not None and str(channel).strip()]
    if populated and len(populated) != len(raw_channels):
        raise ValueError(f"DIA-NN {channel_col} contains an empty channel identifier")
    return populated


def _declared_channel_label(raw_text: str, normalized: str, declared_by_key: dict[str, str]) -> str:
    """The SDRF label of a report channel: the label itself, or the plexDIA label DIA-NN names by that channel."""
    key = normalized.casefold()
    if key in declared_by_key:
        return declared_by_key[key]
    aliases = [
        label
        for label in declared_by_key.values()
        if label in _plexdia_channels() and _plexdia_channels()[label][0].casefold() == key
    ]
    if len(aliases) == 1:
        return aliases[0]
    raise ValueError(
        f"DIA-NN channel {raw_text!r} is not declared in SDRF comment[label]"
        + (f" (it names {', '.join(sorted(aliases))})" if aliases else "")
        + "; channel identifiers must match so intensities can resolve to run samples"
    )


def _channel_label_rows(raw_channels: list[object], declared_labels: set[str] | None) -> list[tuple[str, str, float | None]]:
    """Resolve report channels to distinct canonical SDRF labels and their mass offsets.

    A channel matches an SDRF label of the same name, or the declared plexDIA
    label DIA-NN calls by that channel name (``MTRAQ4`` for ``4``, ``SILAC heavy``
    for ``H``). The mass offset orders the partners of a multiplet; it is null
    for a channel outside the plexDIA labels.
    """
    declared_by_key = {normalize_label(label).casefold(): normalize_label(label) for label in declared_labels or ()}
    rows: list[tuple[str, str, float | None]] = []
    canonical_to_raw: dict[str, str] = {}
    for raw_channel in raw_channels:
        raw_text = str(raw_channel).strip()
        normalized = normalize_label(raw_text)
        if declared_by_key:
            normalized = _declared_channel_label(raw_text, normalized, declared_by_key)

        canonical_key = normalized.casefold()
        previous = canonical_to_raw.get(canonical_key)
        if previous is not None and previous != raw_text:
            raise ValueError(f"DIA-NN channels {previous!r} and {raw_text!r} both canonicalize to {normalized!r}")
        canonical_to_raw[canonical_key] = raw_text
        channels = _plexdia_channels()
        mass = channels[normalized][1] if normalized in channels else dict(channels.values()).get(raw_text)
        rows.append((raw_text, normalized, mass))
    return rows


class DiaNNBaseAdapter(BaseConverter, ABC):
    """Base adapter with DIA-NN-specific loading utilities.

    Subclasses inherit ``_load_diann_report()`` so the logic is defined
    once rather than duplicated across the feature and PG adapters.
    """

    # Temporary copy of the report (see copy_report), removed on close.
    _report_copy: TempFile | None = None

    def _load_diann_report(self, path: str, sdrf_path: str | None) -> dict[str, str]:
        """Expose a DIA-NN report to DuckDB as the ``report`` view, and return the run name of each of its ``Run`` values.

        The view reads the report, or the copy that :func:`copy_report` makes of a
        report DuckDB would scan slowly, removed when the adapter closes. It numbers
        the rows (``file_row_number``), which a copy keeps: DuckDB returns query rows
        in no fixed order, so a pick of a group's first row in report order needs the
        number to be reproducible. If the ``report`` relation already exists it is skipped.
        """
        if self._table_exists("report"):
            self.logger.debug("report already loaded -- skipping reload")
        else:
            self._report_copy = copy_report(self._conn, path, by_column=active_limit() is not None)
            self._conn.execute(
                sql_build(
                    "CREATE VIEW report AS SELECT * FROM read_parquet('$path', file_row_number=true)",
                    path=escape_path(self._report_copy.path if self._report_copy else path),
                )
            )
            self.logger.info("DIA-NN report view created")
        runs = [run for (run,) in self._conn.execute("SELECT DISTINCT Run FROM report ORDER BY Run").fetchall()]
        return self._define_run_name(runs, sdrf_path)

    def close(self):
        """Close the connection and remove the temporary copy of the report."""
        super().close()
        if self._report_copy:
            self._report_copy.remove()
            self._report_copy = None

    def _run_batches(self, run_col: str, runs: list[str], batch_rows: int) -> Iterator[list[str]]:
        """Split *runs*, values of the report column *run_col*, into consecutive batches of about *batch_rows* rows.

        A batch's memory follows its row count, which a fixed number of runs does
        not bound: DIA-NN runs range from thousands to hundreds of thousands of
        precursors.
        """
        counts = dict(self._conn.execute(sql_build("SELECT $run, count(*) FROM report GROUP BY ALL", run=run_col)).fetchall())
        batch: list[str] = []
        rows = 0
        for run in runs:
            batch.append(run)
            rows += counts.get(run, 0)
            if rows >= batch_rows:
                yield batch
                batch, rows = [], 0
        if batch:
            yield batch

    def _register_channel_labels(
        self,
        report_columns: set[str],
        sdrf_path: str | None,
    ) -> str | None:
        """Register canonical DIA-NN channel labels and return the source column."""
        channel_col = next((col for col in ("Channel", "Label") if col in report_columns), None)
        if channel_col is None:
            return None

        quoted_channel = validate_identifier(channel_col)
        raw_channels = [
            row[0]
            for row in self._conn.execute(
                sql_build(
                    """
                    SELECT DISTINCT CAST($channel AS VARCHAR)
                    FROM report
                    ORDER BY CAST($channel AS VARCHAR)
                    """,
                    channel=quoted_channel,
                )
            ).fetchall()
        ]
        raw_channels = _populated_channel_values(raw_channels, channel_col)
        if not raw_channels:
            self.logger.info("DIA-NN %s is empty; treating the report as label-free", channel_col)
            return None

        declared_labels = read_sdrf_labels(sdrf_path)
        rows = _channel_label_rows(raw_channels, declared_labels)

        self._conn.execute("DROP TABLE IF EXISTS diann_channel_labels")
        self._conn.from_df(
            pd.DataFrame(
                rows,
                columns=["channel_value", "canonical_label", "channel_mass"],
            ).astype({"channel_mass": "float64"})
        ).create("diann_channel_labels")
        return channel_col
