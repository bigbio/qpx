"""BaseConverter -- abstract base for all tool-specific converters.

Each converter creates its own DuckDB in-memory connection, loads
tool-specific output, transforms it via SQL into the QPX schema, and pipes
rows into the appropriate Writer.
"""

from __future__ import annotations

import logging
from abc import ABC, abstractmethod
from collections import Counter
from collections.abc import Callable
from itertools import chain

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from qpx.converters.channel_labels import sdrf_runs
from qpx.converters.columnar import by_distinct
from qpx.converters.ptm import compute_precursor_mz, from_proforma
from qpx.core.cleavage import count_missed_cleavages
from qpx.core.engine import create_converter_connection
from qpx.core.files import RUN_FILE_SUFFIX_PATTERN, run_file_stem
from qpx.core.lazy_pandas import pd
from qpx.core.sql import escape_path, sql_build, validate_identifier, validate_table
from qpx.core.struct_lists import file_layouts, restore_sql
from qpx.writers.pepmap import PepMapWriter

# The errors that skip the row they come from, which is counted, rather than stop the conversion.
ROW_ERRORS = (ValueError, TypeError, KeyError, IndexError, ArithmeticError)
# What a function of a row's distinct values gives when it raises one of those.
_FAILED = object()


def _kept_combinations(combinations: np.ndarray, values: list) -> tuple[np.ndarray, list]:
    """The *combinations* renumbered to those they have, and the *values* of those."""
    have, combinations = np.unique(combinations, return_inverse=True)
    return combinations.reshape(-1), [values[combination] for combination in have]


def resolve_columns(
    field_mappings: dict[str, list[str]],
    available_columns: set[str],
) -> dict[str, str]:
    """Resolve QPX fields to actual tool column names.

    For each QPX field, tries candidates in order and returns the first match.
    Skips fields where no candidate matches the available columns.

    Args:
        field_mappings: QPX field name -> ordered list of candidate column names.
        available_columns: Set of column names present in the input data.

    Returns:
        Dict mapping QPX field name -> resolved tool column name.
    """
    resolved = {}
    for qpx_field, candidates in field_mappings.items():
        for candidate in candidates:
            if candidate in available_columns:
                resolved[qpx_field] = candidate
                break
    return resolved


class BaseConverter(ABC):
    """Abstract base class for converter adapters.

    Subclasses implement ``convert()`` which performs:
        1. Load tool output into DuckDB tables
        2. SQL transform into QPX schema columns
        3. Stream results into a Writer (FeatureWriter, PsmWriter, etc.)
    """

    def __init__(
        self,
        duckdb_memory: str | None = None,
        duckdb_threads: int | None = None,
        conn: duckdb.DuckDBPyConnection | None = None,
    ):
        self.logger = logging.getLogger(f"{self.__class__.__module__}.{self.__class__.__name__}")
        if conn is not None:
            self._conn = conn
            self._owns_conn = False
        else:
            self._conn = create_converter_connection(
                memory_limit=duckdb_memory,
                threads=duckdb_threads,
            )
            self._owns_conn = True
        # Accumulate discovered score names during conversion
        self._discovered_scores: set[str] = set()

    # ------------------------------------------------------------------
    # Public adapter API (used by orchestrators)
    # ------------------------------------------------------------------

    def get_discovered_scores(self) -> set[str]:
        """Return the set of score names discovered during conversion."""
        return self._discovered_scores

    def get_resolved_columns(self) -> dict[str, str]:
        """Return QPX field -> resolved tool column mappings.

        Subclasses that perform column resolution (e.g. _resolved, _resolved_pg)
        provide their mappings; default is empty dict.
        """
        return getattr(self, "_resolved_pg", None) or getattr(self, "_resolved", None) or {}

    def get_table_columns(self, table_name: str) -> set[str]:
        """Return column names for a DuckDB table (for column resolution).

        Used by orchestrators that need to resolve columns without accessing
        adapter internals.
        """
        rows = self._conn.execute(
            "SELECT column_name FROM information_schema.columns WHERE table_name=?",
            [table_name],
        ).fetchall()
        return {r[0] for r in rows}

    # ------------------------------------------------------------------
    # Abstract interface
    # ------------------------------------------------------------------

    @abstractmethod
    def convert(self, *args, **kwargs) -> None:
        """Run the full conversion pipeline and write output files.

        Subclasses define their own parameter signatures.
        """
        ...

    # ------------------------------------------------------------------
    # Helpers shared by all converters
    # ------------------------------------------------------------------

    def _write_pepmap(self, output_path: str, pepmap: dict[str, tuple[str, list[str]]], creator: str) -> bool:
        """Write ``{peptidoform: (sequence, proteins)}`` as the pepmap view; returns whether there was anything to write."""
        if not pepmap:
            return False
        sequences, accessions = zip(*pepmap.values())
        counts = np.fromiter(map(len, accessions), dtype=np.int32, count=len(accessions))
        with PepMapWriter(output_path, creator=creator) as writer:
            schema = writer.record_schema
            proteins = schema.field("pg_accessions").type
            names = pa.array(list(chain.from_iterable(accessions)), proteins.value_type.field("accession").type)
            members = pa.StructArray.from_arrays(
                [names if field.name == "accession" else pa.nulls(len(names), field.type) for field in proteins.value_type],
                fields=list(proteins.value_type),
            )
            columns = {
                "sequence": pa.array(sequences, schema.field("sequence").type),
                "peptidoform": pa.array(list(pepmap), schema.field("peptidoform").type),
                "pg_accessions": pa.ListArray.from_arrays(
                    pa.array(np.concatenate([[0], np.cumsum(counts)], dtype=np.int32)), members, type=proteins
                ),
                "is_unique": pa.array(counts == 1),
            }
            writer.write_record_table(
                pa.table([columns.get(field.name, pa.nulls(len(counts), field.type)) for field in schema], schema=schema)
            )
        self.logger.info("Wrote %d pepmap entries to %s", len(counts), output_path)
        return True

    @staticmethod
    def _load_sdrf_enzyme(sdrf_path: str) -> str | None:
        """Load the first enzyme name from SDRF for missed-cleavage computation."""
        from qpx.core.sdrf import SDRFHandler

        enzymes = SDRFHandler(sdrf_path).get_enzymes()
        return str(enzymes[0]) if enzymes else None

    def _define_run_name(self, reported: list[str], sdrf_path: str | None) -> dict[str, str]:
        """Define ``run_name(run)`` in SQL, the name of a *reported* run, and return that of each.

        A run the SDRF has keeps its name: that of ``X.raw.raw`` is ``X.raw``. Another loses a raw-file extension:
        DIA-NN names the run of ``X.wiff.dia``, its copy of ``X.wiff``, ``X.wiff``, and it is the run ``X``. A report
        of files, where ``X.raw`` is always that of the run ``X``, comes without an SDRF.
        """
        complete = {run for run in sdrf_runs(sdrf_path) if run_file_stem(run) != run}
        name = f"regexp_replace(CAST(run AS VARCHAR), '{RUN_FILE_SUFFIX_PATTERN}', '')"
        if complete:
            quoted = ", ".join("'" + run.replace("'", "''") + "'" for run in sorted(complete))
            name = f"CASE WHEN run IN ({quoted}) THEN run ELSE {name} END"
        self._conn.execute(sql_build("CREATE OR REPLACE MACRO run_name(run) AS $name", name=name))
        names = self._conn.execute("SELECT list_transform(?::VARCHAR[], lambda run: run_name(run))", [reported]).fetchall()[0][0]
        repeated = sorted(name for name, count in Counter(names).items() if count > 1)
        if repeated:
            raise ValueError(
                "Runs of the report have one name without a raw-file extension, and no data file of an SDRF tells them "
                f"apart: {', '.join(repeated[:10])}"
            )
        return dict(zip(reported, names))

    def _register_precursor_lookup(self, resolved: dict, enzyme_name: str | None, to_proforma) -> dict:
        """Register the distinct precursors of the ``report`` table as ``precursor_lookup``.

        ``resolved`` maps the field names to the report columns; ``to_proforma``
        converts the tool's modified-sequence notation, whose modifications
        :func:`from_proforma` reads. Returns ``(modified_seq, sequence, charge) -> modifications``.
        """
        return dict(self._register_precursors(resolved, enzyme_name, to_proforma))

    def _register_precursors(
        self, resolved: dict, enzyme_name: str | None, to_proforma
    ) -> list[tuple[tuple[str, str, int], list | None]]:
        """Register the precursors as :meth:`_register_precursor_lookup` does, numbered by ``precursor_index``.

        Returns each precursor's ``(modified_seq, sequence, charge)`` and modifications,
        in ``precursor_index`` order.
        """
        precursors = self._conn.execute(
            sql_build(
                "SELECT DISTINCT $mc, $sc, $cc FROM report",
                mc=validate_identifier(resolved["modified_sequence"]),
                sc=validate_identifier(resolved["sequence"]),
                cc=validate_identifier(resolved["charge"]),
            )
        ).fetchall()
        self.logger.info("Pre-computing %d unique precursors", len(precursors))

        registered: list[tuple[tuple[str, str, int], list | None]] = []
        rows = []
        for index, (modified_seq, sequence, charge) in enumerate(precursors):
            modified_seq = str(modified_seq)
            sequence = str(sequence)
            charge = int(charge)
            peptidoform = to_proforma(modified_seq)
            # As the tool's to_modifications reads them, without converting the sequence again.
            _, modifications = from_proforma(peptidoform, sequence, meta=None)
            calculated_mz = compute_precursor_mz(peptidoform, charge)
            missed = count_missed_cleavages(sequence, enzyme_name) if enzyme_name else None
            registered.append(((modified_seq, sequence, charge), modifications))
            rows.append((modified_seq, sequence, charge, peptidoform, calculated_mz, missed, index))

        self._conn.execute("DROP TABLE IF EXISTS precursor_lookup")
        self._conn.from_df(
            pd.DataFrame(
                rows,
                columns=[
                    "modified_sequence",
                    "sequence",
                    "charge",
                    "peptidoform",
                    "calculated_mz",
                    "missed_cleavages",
                    "precursor_index",
                ],
            )
        ).create("precursor_lookup")
        self.logger.info("Registered precursor_lookup temp table in DuckDB")
        return registered

    @staticmethod
    def _assemble_feature_table(table: pa.Table, target_schema: pa.Schema, mods_array: pa.Array, pg_array: pa.Array) -> pa.Table:
        """Assemble feature columns in schema order, casting or filling nulls."""
        columns = {}
        for field in target_schema:
            if field.name == "modifications":
                columns[field.name] = mods_array
            elif field.name == "pg_accessions":
                columns[field.name] = pg_array
            elif field.name in table.schema.names:
                col = table.column(field.name)
                if col.type != field.type:
                    try:
                        col = col.cast(field.type, safe=False)
                    except (pa.ArrowInvalid, pa.ArrowNotImplementedError):
                        col = pa.array(col.to_pylist(), type=field.type)
                columns[field.name] = col
            else:
                columns[field.name] = pa.nulls(len(table), type=field.type)
        return pa.table(columns, schema=target_schema)

    def _kept_rows(
        self, batch: pa.RecordBatch, groups: list[tuple[list[str], Callable[[dict], object]]], row_label: str
    ) -> tuple[pa.RecordBatch, list[tuple[np.ndarray, list]]] | None:
        """The rows of *batch* that each of the *groups* keeps, ``(columns, fn)`` with *fn* worked out once per distinct combination.

        Returns those rows and, per group, each kept row's combination and *fn* of each
        combination they have; None when no row is kept. A combination for which *fn* returns
        None drops its rows; one on which it raises a row error has its rows skipped and counted.
        """

        def guarded(fn: Callable[[dict], object]) -> Callable[[dict], object]:
            def attempt(row: dict) -> object:
                try:
                    return fn(row)
                except ROW_ERRORS as exc:
                    self.logger.debug("Skipping %s row: %s", row_label, exc)
                    return _FAILED

            return attempt

        # Per row: 0 when a group failed on it, 1 when one dropped it, 2 when all keep it.
        outcome = np.full(batch.num_rows, 2, dtype=np.int8)
        found = []
        for names, fn in groups:
            combinations, values = by_distinct(batch, names, guarded(fn))
            codes = np.array([0 if value is _FAILED else 1 if value is None else 2 for value in values], dtype=np.int8)
            outcome = np.minimum(outcome, codes[combinations])
            found.append((combinations, values))
        kept = outcome == 2
        skipped = int(np.count_nonzero(outcome == 0))
        if skipped:
            total = skipped + int(np.count_nonzero(kept))
            self.logger.warning("Skipped %d / %d %s rows (%.1f%%) in batch", skipped, total, row_label, 100 * skipped / total)
        if not kept.all():
            batch = batch.filter(pa.array(kept))
            found = [_kept_combinations(combinations[kept], values) for combinations, values in found]
        return (batch, found) if batch.num_rows else None

    def _table_exists(self, name: str) -> bool:
        """Return True if *name* is registered as a DuckDB table or view."""
        rows = self._conn.execute(
            "SELECT 1 FROM information_schema.tables WHERE table_name = ? LIMIT 1",
            [name],
        ).fetchall()
        return len(rows) > 0

    def _load_parquet(self, table_name: str, path: str) -> None:
        """Load a Parquet file into a DuckDB table."""
        safe = escape_path(path)
        tbl = validate_table(table_name)
        layouts = file_layouts(pq.read_metadata(path).metadata)
        items = ", ".join(restore_sql(column, layout) for column, layout in layouts.items())
        projection = sql_build("* REPLACE ($items)", items=items) if items else "*"
        self._conn.execute(
            sql_build(
                "CREATE OR REPLACE TABLE $tbl AS SELECT $projection FROM read_parquet('$path')",
                tbl=tbl,
                projection=projection,
                path=safe,
            )
        )
        count = self._conn.execute(sql_build("SELECT COUNT(*) FROM $tbl", tbl=tbl)).fetchall()[0][0]
        self.logger.info(f"Loaded {count:,} rows into '{table_name}' from {path}")

    def _query_batched(self, sql: str, batch_size: int = 500_000, group_rows: int | None = None):
        """Execute *sql* and yield result batches as Arrow record batches.

        ``to_arrow_reader()`` returns a ``RecordBatchReader`` (iterable of
        ``RecordBatch``) that streams the query instead of materializing it.
        With *group_rows*, a batch is also cut where a multiple of *group_rows* rows ends, so that a
        writer of row groups that size gets each group as soon as its last row is converted.
        """
        reader = self._conn.sql(sql).to_arrow_reader(batch_size)
        done = 0
        for batch in reader:
            while batch.num_rows > 0:
                rows = min(batch.num_rows, group_rows - done % group_rows) if group_rows else batch.num_rows
                yield batch.slice(0, rows)
                batch = batch.slice(rows)
                done += rows

    # ------------------------------------------------------------------
    # Score tracking
    # ------------------------------------------------------------------

    def _track_scores(self, records: list[dict]) -> None:
        """Collect score names from a batch of records into ``_discovered_scores``.

        Scans both ``additional_scores`` and per-position scores inside
        ``modifications`` so that site localization scores (e.g.
        localization_probability) are included in ontology.parquet.
        """
        for rec in records:
            scores = rec.get("additional_scores")
            if scores:
                for s in scores:
                    name = s.get("score_name")
                    if name:
                        self._discovered_scores.add(name)
            # Also collect scores from modification positions
            modifications = rec.get("modifications")
            if modifications:
                for mod in modifications:
                    positions = mod.get("positions")
                    if positions:
                        for pos in positions:
                            pos_scores = pos.get("scores")
                            if pos_scores:
                                for s in pos_scores:
                                    name = s.get("score_name")
                                    if name:
                                        self._discovered_scores.add(name)

    # ------------------------------------------------------------------
    # Lifecycle
    # ------------------------------------------------------------------

    def close(self):
        """Close the DuckDB connection (only if we created it)."""
        if self._conn and self._owns_conn:
            try:
                self._conn.close()
            except Exception:
                self.logger.debug("Failed to close DuckDB connection", exc_info=True)
            self._conn = None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
