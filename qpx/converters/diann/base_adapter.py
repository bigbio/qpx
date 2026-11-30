"""Shared base adapter for DIA-NN converters.

Provides common data-loading helpers used by both
:class:`DiannFeatureAdapter` and :class:`DiannPgAdapter`.
"""

from __future__ import annotations

import logging
from typing import Iterator

import duckdb
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from sdrf_pipelines.converters.diann.constants import PLEXDIA_REGISTRY

from qpx.converters.base import BaseConverter
from qpx.converters.channel_labels import normalize_label, read_sdrf_labels
from qpx.core.engine import TempFile, memory_limit_bytes
from qpx.core.files import RUN_FILE_SUFFIX_PATTERN
from qpx.core.sql import escape_path, sql_build, validate_identifier
from qpx.writers.parallel_parquet import parquet_writer

logger = logging.getLogger(__name__)

# DIA-NN channel name and mass offset of each canonical plexDIA label, from the
# sdrf-pipelines registry that builds DIA-NN's --channels (MTRAQ4 -> "4", SILAC
# heavy -> "H"), and the mass offset of each channel name.
_PLEXDIA_CHANNELS = {
    label: (channel["channel_name"], channel["masses"][0])
    for registry in PLEXDIA_REGISTRY.values()
    for label, channel in registry["channels"].items()
}
_CHANNEL_MASSES = dict(_PLEXDIA_CHANNELS.values())

# Report rows per conversion batch of runs. The feature step of a 5.4 M-row
# DIA-NN 2.5 report peaks at 4.3 GB with it, against 6.9 GB in one batch.
BATCH_ROWS = 1_000_000

# Bytes of a --max-memory limit per report row of a batch. A batch takes about 3 KB of
# memory per report row at its peak, being written while the next one is assembled, so
# the batches under a limit below 16GB take about a fifth of it.
_LIMIT_BYTES_PER_BATCH_ROW = 15_000


def report_batch_rows(memory_limit: str | None) -> int:
    """Report rows per batch: :data:`BATCH_ROWS`, or fewer under a *memory_limit* below 16GB."""
    if memory_limit is None:
        return BATCH_ROWS
    return min(BATCH_ROWS, memory_limit_bytes(memory_limit) // _LIMIT_BYTES_PER_BATCH_ROW)


# Rows per row group of a report's temporary Parquet copy, DuckDB's own row group size.
_COPY_ROW_GROUP_ROWS = 122_880

# Threads that copy a gzipped report: DuckDB decompresses it on one thread, which four keep
# busy, and every further thread only holds more rows (PXD036609 ten times over: 2.3 s and
# 1.2 GiB on four threads, 2.4 s and 2.8 GiB on 24).
_GZIP_COPY_THREADS = 4

# Raw-file extensions stripped from a report ``Run`` to give ``run_file_name``.


def copy_report(conn: duckdb.DuckDBPyConnection, path: str) -> TempFile | None:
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
            _copy_parquet(path, copy.path)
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
        conn.execute(
            sql_build(
                "COPY (SELECT * FROM read_csv_auto('$path', delim='\t', header=true, auto_detect=true, "
                "null_padding=true)) TO '$copy' (FORMAT parquet, PRESERVE_ORDER true)",
                path=escape_path(path),
                copy=escape_path(copy),
            )
        )
    finally:
        if capped:
            conn.execute(sql_build("SET threads=$val", val=str(threads)))


def _copy_parquet(path: str, copy: str) -> None:
    """Write the Parquet file *path* to *copy* in row groups of :data:`_COPY_ROW_GROUP_ROWS` rows, a group of each column read at a time.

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
            for batch in report.iter_batches(batch_size=_COPY_ROW_GROUP_ROWS):
                writer.write_table(pa.Table.from_batches([batch]), row_group_size=_COPY_ROW_GROUP_ROWS)
        finally:
            writer.close()


def run_name_sql(run_expr: str) -> str:
    """SQL for a report ``Run`` value without its raw-file extension."""
    return f"regexp_replace(CAST({run_expr} AS VARCHAR), '{RUN_FILE_SUFFIX_PATTERN}', '')"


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
        if label in _PLEXDIA_CHANNELS and _PLEXDIA_CHANNELS[label][0].casefold() == key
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
        mass = _PLEXDIA_CHANNELS[normalized][1] if normalized in _PLEXDIA_CHANNELS else _CHANNEL_MASSES.get(raw_text)
        rows.append((raw_text, normalized, mass))
    return rows


class DiaNNBaseAdapter(BaseConverter):
    """Base adapter with DIA-NN-specific loading utilities.

    Subclasses inherit ``_load_diann_report()`` so the logic is defined
    once rather than duplicated across the feature and PG adapters.
    """

    # Temporary copy of the report (see copy_report), removed on close.
    _report_copy: TempFile | None = None

    def _load_diann_report(self, path: str) -> None:
        """Expose a DIA-NN report to DuckDB as the ``report`` view.

        The view reads the report, or the copy that :func:`copy_report` makes of a
        report DuckDB would scan slowly, removed when the adapter closes. It numbers
        the rows (``file_row_number``), which a copy keeps: DuckDB returns query rows
        in no fixed order, so a pick of a group's first row in report order needs the
        number to be reproducible. If the ``report`` relation already exists it is skipped.
        """
        if self._table_exists("report"):
            self.logger.debug("report already loaded -- skipping reload")
            return
        self._report_copy = copy_report(self._conn, path)
        self._conn.execute(
            sql_build(
                "CREATE VIEW report AS SELECT * FROM read_parquet('$path', file_row_number=true)",
                path=escape_path(self._report_copy.path if self._report_copy else path),
            )
        )
        self.logger.info("DIA-NN report view created")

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
