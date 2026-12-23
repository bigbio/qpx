"""Shared base adapter for Spectronaut converters.

Provides common data-loading helpers used by both
:class:`SpectronautFeatureAdapter` and :class:`SpectronautPgAdapter`.
"""

from __future__ import annotations

import shutil
from abc import ABC

from qpx.converters.base import BaseConverter
from qpx.converters.spectronaut.report_layout import (
    RUN_COLUMN,
    TEXT_COLUMNS,
    decimal_points_sql,
    decimal_separators_sql,
    long_columns,
    melted_report_sql,
    open_report,
    pivot_columns,
    report_header,
    unavailable_views,
)
from qpx.core.engine import TempFile
from qpx.core.sql import escape_path, literal_path, sql_build, validate_identifier

# Reads a TSV report with all of its cells as text.
_TEXT_READER = "read_csv(?, delim='\t', header=true, all_varchar=true, null_padding=true)"
# Characters read from the start of a TSV report to tell UTF-8 from Windows-1252, in which
# Spectronaut 15 writes the dash of every EG.Label (byte 0x97).
_ENCODING_PROBE_CHARS = 1 << 20


def _is_utf8(path: str) -> bool:
    """Whether the start of the TSV (or gzipped TSV) report *path* decodes as UTF-8."""
    try:
        with open_report(path, errors="strict") as handle:
            handle.read(_ENCODING_PROBE_CHARS)
    except UnicodeDecodeError:
        return False
    return True


def _utf8_copy(conn, path: str) -> TempFile:
    """A UTF-8 copy, in *conn*'s ``temp_directory``, of the Windows-1252 TSV (or gzipped TSV) report *path*."""
    copy = TempFile.create(conn, "qpx_spectronaut_report_", ".tsv")
    try:
        with (
            open_report(path, encoding="cp1252", errors="strict", newline="") as source,
            open(copy.path, "w", encoding="utf-8", newline="") as target,
        ):
            shutil.copyfileobj(source, target, 1 << 22)
    except BaseException:
        copy.remove()
        raise
    return copy


class SpectronautBaseAdapter(BaseConverter, ABC):
    """Base adapter with Spectronaut-specific loading utilities.

    Subclasses inherit ``_load_spectronaut_report()`` so the logic is defined
    once rather than duplicated across the feature and PG adapters.
    """

    # UTF-8 copy of a Windows-1252 report (see _utf8_copy), removed on close.
    _report_copy: TempFile | None = None

    def _load_spectronaut_report(self, path: str, sdrf_path: str | None) -> list[str]:
        """Create the ``report`` view of a Spectronaut report, if there is none, and ``run_name`` for its runs, which it returns."""
        if self._table_exists("report"):
            self.logger.debug("report view already loaded -- skipping reload")
        else:
            self._create_report_view(path)
        distinct = sql_build("SELECT DISTINCT $run FROM report ORDER BY $run", run=validate_identifier(RUN_COLUMN))
        runs = [run for (run,) in self._conn.execute(distinct).fetchall()]
        self.logger.info("Discovered %d runs from report", len(runs))
        # The columns of a pivot report have the names of files, the rows of a long one those of runs.
        self._define_run_name(runs, None if pivot_columns(report_header(path)) else sdrf_path)
        return runs

    def _create_report_view(self, path: str) -> None:
        """Create a DuckDB view over a Spectronaut report file.

        Uses ``CREATE VIEW`` so DuckDB reads from the file lazily with
        column pruning and predicate pushdown.

        Supports TSV, gzipped TSV and Parquet formats.  Decimal separator is auto-detected
        for TSV files.  A pivot report (one column per run) is melted to the
        long layout in a temporary table.  A TSV report in Windows-1252
        (Spectronaut 15) is read from a UTF-8 copy, removed when the adapter closes.

        Args:
            path: Filesystem path to the Spectronaut report file.
        """
        if not path.endswith(".parquet") and not _is_utf8(path):
            # DuckDB reads other text encodings only through an extension it would download.
            self.logger.info("%s is not UTF-8; reading it as Windows-1252", path)
            self._report_copy = _utf8_copy(self._conn, path)
            path = self._report_copy.path
        safe_path = escape_path(path)
        header = report_header(path)
        if pivot_columns(header):
            self._load_pivot_report(path, header)
        elif path.endswith(".parquet"):
            self._conn.execute(
                sql_build(
                    "CREATE VIEW report AS SELECT * FROM read_parquet('$path')",
                    path=safe_path,
                )
            )
        else:
            dec_sep = self._detect_decimal_separator(path, header)
            self.logger.info("Detected decimal separator: '%s'", dec_sep)
            types = ", ".join(f"'{column}': 'VARCHAR'" for column in TEXT_COLUMNS if column in header)
            self._conn.execute(
                sql_build(
                    """CREATE VIEW report AS
                SELECT * FROM read_csv_auto('$path',
                    delim='\t', header=true, auto_detect=true,
                    null_padding=true, decimal_separator='$dec', types={$types})""",
                    path=safe_path,
                    dec=dec_sep,
                    types=types,
                )
            )
        count = self._conn.execute("SELECT COUNT(*) FROM report").fetchall()[0][0]
        self.logger.info("Spectronaut report view created (%d rows)", count)

    def close(self):
        """Close the connection and remove the UTF-8 copy of the report."""
        super().close()
        if self._report_copy:
            self._report_copy.remove()
            self._report_copy = None

    def _detect_decimal_separator(self, path: str, header: list[str]) -> str:
        """The decimal separator of a TSV report, from the first number with decimals that DuckDB finds in it.

        European Spectronaut exports use ``,`` (comma) as decimal separator,
        while English exports use ``.`` (period).

        Returns:
            ``','`` or ``'.'``.
        """
        query = sql_build(
            "SELECT separators FROM (SELECT $separators AS separators FROM $reader) WHERE separators <> '' LIMIT 1",
            separators=decimal_separators_sql(header),
            reader=_TEXT_READER,
        )
        found = self._conn.execute(query, [literal_path(path)]).fetchone()
        return found[0][0] if found else "."

    def _load_pivot_report(self, path: str, header: list[str]) -> None:
        """Melt a pivot report into the ``report`` table; a quantity column can hold ``Filtered``, so all are read as text."""
        columns, reader = ("*", "read_parquet(?)") if path.endswith(".parquet") else (decimal_points_sql(header), _TEXT_READER)
        self.logger.info("Melting Spectronaut pivot report: %d runs", len(pivot_columns(header)))
        self._conn.execute(
            sql_build("CREATE TEMP TABLE report_pivot AS SELECT $columns FROM $reader", columns=columns, reader=reader),
            [literal_path(path)],
        )
        self._conn.execute(sql_build("CREATE TEMP TABLE report AS $query", query=melted_report_sql(header, "report_pivot")))
        self._conn.execute("DROP TABLE report_pivot")

    def _require_view(self, path: str, view: str) -> None:
        """Raise a clear error when the report at *path* cannot produce *view*."""
        reason = unavailable_views(long_columns(report_header(path))).get(view)
        if reason:
            raise ValueError(f"Cannot convert {path} to the {view} view: {reason}")

    def _get_report_columns(self) -> set[str]:
        """Return column names in the DuckDB report view."""
        return {
            c[0]
            for c in self._conn.execute("SELECT column_name FROM information_schema.columns WHERE table_name='report'").fetchall()
        }
