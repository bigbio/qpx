"""DIA-NN PG adapter -- report.tsv (+ optional pg_matrix.tsv) to pg.parquet.

Loads a DIA-NN ``report.tsv`` and optionally the ``pg_matrix.tsv`` into
DuckDB, aggregates protein-group quantities and scores per group, run and
channel, and writes through ``PgWriter``.

Key schema changes:
    - ``reference_file_name`` -> ``run_file_name``
    - ``is_decoy`` (int, 0/1) -> ``is_decoy`` (bool)
    - Intensities struct: ``{sample_accession, channel, intensity}`` ->
      ``{label, intensity}``
"""

from __future__ import annotations

import logging
import re
from concurrent.futures import ThreadPoolExecutor
from typing import Optional

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.base import resolve_columns
from qpx.converters.diann.base_adapter import (
    BATCH_ROWS,
    DiaNNBaseAdapter,
    decoy_protein_group_sql,
    run_name_sql,
)
from qpx.converters.diann.pg_columns import (
    _ADDITIONAL_QUANTITIES,
    _ADDITIONAL_SCORES,
    _CHANNEL_SCORES,
    _additional_scores,
    _batch_codes,
    _BatchCodes,
    _canonical_pg_membership,
    _intensity_columns,
    _record_columns,
    _text,
)
from qpx.converters.mappings import get_field_mappings
from qpx.core.files import RUN_FILE_SUFFIX_PATTERN
from qpx.core.lazy_pandas import pd
from qpx.core.query import _escape_sql_string
from qpx.core.sql import sql_build, validate_identifier
from qpx.writers.pg import PgWriter

logger = logging.getLogger(__name__)

_BATCH_SQL = """
            SELECT
                $select_clause
            FROM report
            $channel_join
            WHERE $run_col IN ($placeholders)
              AND $pg_col IS NOT NULL
              $qvalue_filter
            """

_EXT_RE = re.compile(RUN_FILE_SUFFIX_PATTERN)

# Extra columns needed for PG aggregation but not in the field mappings
_PG_EXTRA_COLS = [
    ('"Proteotypic"', "proteotypic"),
    ('"Stripped.Sequence"', "stripped_sequence"),
    ('"Precursor.Id"', "precursor_id"),
    # Raw protein-group quantity (label-free primary intensity). Kept distinct
    # from PG.MaxLFQ (additional_intensities) so the primary value is not the
    # MaxLFQ matrix number duplicated under the "LFQ" label.
    ('"PG.Quantity"', "pg_quantity_raw"),
    ('"PG.PEP"', "pg_pep"),
    ('"PG.Normalised"', "pg_normalised"),
    ('"PG.TopN"', "pg_topn"),
    ('"Genes.MaxLFQ"', "genes_maxlfq"),
    ('"Genes.MaxLFQ.Unique"', "genes_maxlfq_unique"),
    ('"Genes.TopN"', "genes_topn"),
    ('"Genes.Quantity"', "genes_quantity"),
    ('"Genes.Normalised"', "genes_normalised"),
    ('"PG.MaxLFQ.Quality"', "pg_maxlfq_quality"),
    ('"Genes.MaxLFQ.Quality"', "genes_maxlfq_quality"),
    ('"Genes.MaxLFQ.Unique.Quality"', "genes_maxlfq_unique_quality"),
    # Enterprise empirical qualities of the MaxLFQ quantities
    ('"PG.MaxLFQ.Empirical.Quality"', "pg_maxlfq_empirical_quality"),
    ('"Genes.MaxLFQ.Empirical.Quality"', "genes_maxlfq_empirical_quality"),
    ('"Genes.MaxLFQ.Empirical.Unique.Quality"', "genes_maxlfq_empirical_unique_quality"),
    ('"Lib.PG.Q.Value"', "lib_pg_qvalue"),
    ('"Protein.Q.Value"', "protein_qvalue"),
]

# The report column of each name the pg view writes in additional_intensities and additional_scores,
# the source column of its ontology row.
_ALIAS_COLUMNS = {alias: column.strip('"') for column, alias in _PG_EXTRA_COLS} | {
    "lfq": get_field_mappings("diann", "pg")["lfq"][0]
}
PG_SOURCE_COLUMNS = {name: [_ALIAS_COLUMNS[alias]] for alias, name in _ADDITIONAL_QUANTITIES} | {
    name: [_ALIAS_COLUMNS[name]] for name in _ADDITIONAL_SCORES
}

# Precursor q-value column filtered by ``qvalue_threshold``, as in the feature view.
_PRECURSOR_QVALUE_COL = "Q.Value"

# Present when DIA-NN ran with --report-decoys (1 = decoy precursor).
_DECOY_COL = "Decoy"

# Proteotypic flags in a text column: int, float and bool flags as they print.
_PROTEOTYPIC_VALUES = ("1", "1.0", "True")

# Protein-group quantities, aggregated per (group, run, channel).
_QUANTITY_COLUMNS = ("pg_quantity_raw", *(alias for alias, _ in _ADDITIONAL_QUANTITIES))

# The relation a batch's report rows are registered as for the aggregation queries.
_ROWS_VIEW = "diann_pg_batch_rows"

# One row per (protein group, run): its smallest producer representation, the
# batch positions of its first rows in report order with a name and with a gene,
# and its distinct stripped sequences and features, overall and among proteotypic
# rows.
_GROUPS_SQL = f"""
    SELECT
        _key,
        _run,
        min(_raw) AS _leader,
        arg_min(_row, _order) FILTER (WHERE _has_names) AS _names_row,
        arg_min(_row, _order) FILTER (WHERE _has_genes) AS _genes_row,
        count(DISTINCT _sequence) AS total_sequences,
        count(DISTINCT _sequence) FILTER (WHERE _proteotypic) AS unique_sequences,
        count(DISTINCT _feature) AS total_features,
        count(DISTINCT _feature) FILTER (WHERE _proteotypic) AS unique_features
    FROM {_ROWS_VIEW}
    WHERE _key >= 0
    GROUP BY _key, _run
    ORDER BY _key, _run
"""


def _best_sql(column: str, higher_better: bool) -> str:
    """SQL for a score's best value in a group; a zero best keeps the sign of the first zero in report order."""
    best = f"{'max' if higher_better else 'min'}({column})"
    return f"CASE WHEN {best} = 0 THEN arg_min({column}, _order) FILTER (WHERE {column} = 0) ELSE {best} END AS {column}"


# One row per (protein group, run, channel). PG.Quantity / PG.MaxLFQ are
# protein-group-level values that DIA-NN repeats identically on every precursor
# row of a group within a run and channel, so a group's rows should agree. When
# annotation noise merges rows that disagree on the quantity, picking the "first"
# row makes the emitted intensity depend on SQL row order, which is undefined. The
# max of the measured values is deterministic, order-independent, and equal to the
# shared value in the normal (consistent) case; the conflict flag keeps a real
# disagreement visible. A score takes its best value.
_CHANNELS_SQL = (
    "SELECT _key, _run, _label, "
    + ", ".join(
        [f"max({column}) AS {column}, min({column}) < max({column}) AS _conflict_{column}" for column in _QUANTITY_COLUMNS]
        + [_best_sql(column, higher_better) for column, higher_better in _CHANNEL_SCORES.items()]
    )
    + f" FROM {_ROWS_VIEW} WHERE _key >= 0 AND _label >= 0 GROUP BY _key, _run, _label ORDER BY _key, _run, _label"
)


def _codes(values: pa.ChunkedArray) -> pa.Array:
    """One integer per distinct value, null for null, to count distinct values by."""
    return pc.dictionary_encode(values.combine_chunks()).indices


def _floats(values: pa.ChunkedArray) -> np.ndarray:
    """A float column as float64, NaN for null."""
    return pc.fill_null(values, np.nan).to_numpy()


def _numeric(column: pa.ChunkedArray) -> np.ndarray:
    """Vectorised ``safe_float``: float64 values, NaN where missing or not numeric."""
    if pa.types.is_string(column.type) or pa.types.is_large_string(column.type):
        return pd.to_numeric(column.to_pandas(), errors="coerce").to_numpy(dtype="float64")
    return _floats(pc.cast(column, pa.float64(), safe=False))


def _positive(column: pa.ChunkedArray) -> np.ndarray:
    """Positive quantities as float64, NaN for missing, NaN, zero or negative values.

    DIA-NN writes 0 for a quantity it did not compute: QuantUMS (DIA-NN 2.x)
    reports ``PG.MaxLFQ = 0`` for an identified group it could not quantify, and
    leaves the group's pg_matrix cell empty. pg.md represents that sentinel as null.
    """
    values = _numeric(column)
    return np.where(values > 0, values, np.nan)


def _proteotypic(column: pa.ChunkedArray) -> pa.ChunkedArray:
    """Whether DIA-NN flags each row proteotypic: 1 in a numeric column, true in a boolean one, or their text."""
    if pa.types.is_boolean(column.type):
        flags = column
    elif pa.types.is_integer(column.type) or pa.types.is_floating(column.type):
        flags = pc.equal(column, 1)
    else:
        flags = pc.is_in(pc.cast(column, pa.string()), value_set=pa.array(_PROTEOTYPIC_VALUES))
    return pc.fill_null(flags, False)


def _annotated(column: pa.ChunkedArray) -> pa.ChunkedArray:
    """Whether each row has a non-empty name or gene annotation."""
    return pc.fill_null(pc.not_equal(_text(column), ""), False)


def _matrix_fallback(keys: list[str], runs: list[str], pg_matrix_indexed: pd.DataFrame) -> np.ndarray:
    """Return each (group, run) pair's PG matrix quantity, NaN when missing, NaN, zero or negative."""
    runs = pd.Index(runs)
    matrix_runs = [run for run in runs.unique() if run in pg_matrix_indexed.columns]
    values = np.full(len(keys), np.nan)
    if matrix_runs:
        rows = pg_matrix_indexed.index.get_indexer(keys)
        cols = pd.Index(matrix_runs).get_indexer(runs)
        found = (rows >= 0) & (cols >= 0)
        values[found] = pg_matrix_indexed[matrix_runs].to_numpy(dtype="float64")[rows[found], cols[found]]
    return np.where(values > 0, values, np.nan)


class DiannPgAdapter(DiaNNBaseAdapter):
    """Convert DIA-NN report + PG matrix to ``pg.parquet``.

    Usage::

        with DiannPgAdapter() as adapter:
            adapter.convert(
                diann_report="report.tsv",
                pg_matrix_path="pg_matrix.tsv",
                output_path="pg.parquet",
                sdrf_path="sdrf.tsv",
            )
    """

    def convert(
        self,
        diann_report: str,
        pg_matrix_path: Optional[str],
        output_path: str,
        sdrf_path: Optional[str] = None,
        batch_rows: int = BATCH_ROWS,
        creator: str = "diann",
        qvalue_threshold: Optional[float] = None,
    ) -> None:
        """Run the DIA-NN report+matrix -> pg.parquet conversion.

        Args:
            diann_report: Path to the DIA-NN ``report.tsv``.
            pg_matrix_path: Optional DIA-NN ``pg_matrix.tsv``. A label-free group
                without PG.MaxLFQ in the report takes the matrix value; the
                report alone gives the pg view, and DIA-NN writes no matrix for
                a channel (plexDIA) report.
            output_path: Destination Parquet path.
            sdrf_path: Optional SDRF file for sample mapping.
            batch_rows: Report rows to aggregate per batch of runs.
            creator: Creator tag in Parquet metadata.
            qvalue_threshold: Optional precursor ``Q.Value`` cutoff. Filtering is
                opt-in (bigbio/qpx#241): with the default ``None`` every protein
                group in the report is emitted. When a threshold is provided,
                only precursor rows with ``Q.Value`` below it are aggregated, the
                rows the feature view keeps. PG-level q-values and ``PG.PEP`` are
                carried for every group and never filtered (bigbio/qpx#342).
        """
        # Step 1: Load report into DuckDB
        self._load_diann_report(diann_report)

        # Step 2: Load PG matrix and pre-index for O(1) lookups
        pg_matrix_indexed = self._load_pg_matrix(pg_matrix_path).set_index("pg_accessions") if pg_matrix_path else None

        # Step 3: Cache report columns and resolve mappings (once, not per batch)
        report_cols = {
            c[0]
            for c in self._conn.execute("SELECT column_name FROM information_schema.columns WHERE table_name='report'").fetchall()
        }
        self._resolved_pg = resolve_columns(get_field_mappings("diann", "pg"), report_cols)
        channel_col = self._register_channel_labels(report_cols, sdrf_path)

        # Step 4: Get unique runs and process in batches
        runs = self._get_unique_runs()

        quantified = 0
        batches = list(self._run_batches(validate_identifier(self._resolved_pg["run_file_name"]), runs, batch_rows))
        # A worker thread queries the next batch's rows, on its own cursor, while this one is aggregated and written.
        with (
            PgWriter(output_path, creator=creator, struct_tables="diann") as writer,
            self._conn.cursor() as cursor,
            ThreadPoolExecutor(max_workers=1, thread_name_prefix="qpx-diann-pg-batch") as pool,
        ):

            def query(batch_runs: list[str]) -> pa.Table:
                return cursor.sql(self._build_batch_sql(batch_runs, report_cols, channel_col, qvalue_threshold)).to_arrow_table()

            pending = pool.submit(query, batches[0]) if batches else None
            done = 0
            for index, batch_runs in enumerate(batches):
                self.logger.info("Processing PG runs %d-%d of %d", done + 1, done + len(batch_runs), len(runs))
                done += len(batch_runs)
                report = pending.result()
                pending = pool.submit(query, batches[index + 1]) if index + 1 < len(batches) else None
                table = self._process_batch(report, pg_matrix_indexed, writer.record_schema, channel_col)
                if table is not None:
                    entries = table.column("intensities").combine_chunks().flatten()
                    quantified += len(entries) - entries.field("intensity").null_count
                    writer.write_record_table(table)

        if runs and not quantified:
            self.logger.warning(
                "No DIA-NN protein group has a quantity: the report carries no positive PG.Quantity or PG.MaxLFQ, "
                "so every pg intensity is null"
            )
        self.logger.info(f"DIA-NN PG conversion complete -> {output_path}")

    # ------------------------------------------------------------------
    # Data loading
    # ------------------------------------------------------------------

    def _load_pg_matrix(self, path: str) -> pd.DataFrame:
        """Load the DIA-NN PG matrix TSV."""
        # Resolve against TSV header columns (may differ from report)
        header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
        header_set = set(header)
        pg_matrix_resolved = resolve_columns(get_field_mappings("diann", "pg"), header_set)
        pg_col = pg_matrix_resolved["pg_accessions"]
        names_col = pg_matrix_resolved["pg_names"]
        genes_col = pg_matrix_resolved["gg_accessions"]

        meta_cols = {pg_col, names_col, genes_col, "Protein.Ids", "First.Protein.Description"}
        run_cols = [c for c in header if c not in meta_cols]
        usecols = [pg_col, names_col, genes_col] + run_cols
        df = pd.read_csv(path, sep="\t", usecols=usecols)
        df.rename(
            columns={
                pg_col: "pg_accessions",
                names_col: "pg_names",
                genes_col: "gg_accessions",
            },
            inplace=True,
        )
        # Strip common file extensions from run column names
        df.columns = [_EXT_RE.sub("", c) for c in df.columns]
        df["pg_accessions"] = df["pg_accessions"].map(_canonical_pg_membership)
        duplicate_keys = sorted(df.loc[df["pg_accessions"].duplicated(keep=False), "pg_accessions"].unique())
        if duplicate_keys:
            raise ValueError(
                "DIA-NN PG matrix contains duplicate canonical protein-group memberships: " + ", ".join(duplicate_keys[:10])
            )
        return df

    def _get_unique_runs(self) -> list[str]:
        """Get sorted list of unique Run values from the report."""
        run_col = self._resolved_pg["run_file_name"]
        qcol = validate_identifier(run_col)
        rows = self._conn.execute(
            sql_build(
                "SELECT DISTINCT $col FROM report ORDER BY $col",
                col=qcol,
            )
        ).fetchall()
        return [r[0] for r in rows]

    # ------------------------------------------------------------------
    # Batch processing
    # ------------------------------------------------------------------

    def _batch_select_parts(self, actual_report_cols: set[str], channel_col: str | None) -> list[str]:
        """Build the source and aggregation columns for a PG batch."""
        # Build SQL SELECT clause from resolved field mappings
        r = self._resolved_pg

        # Decoy rows form their own group with DECOY_ accessions.
        pg_group = f'"{r["pg_accessions"]}"'
        if _DECOY_COL in actual_report_cols:
            pg_group = decoy_protein_group_sql(pg_group, f'"{_DECOY_COL}"')
        select_parts = [f"{pg_group} AS pg_accessions"]
        select_parts += [f'"{col}" AS {qpx_field}' for qpx_field, col in r.items() if qpx_field != "pg_accessions"]
        # Add extra columns needed for aggregation (guarded by presence)
        for src_col, alias in _PG_EXTRA_COLS:
            raw_name = src_col.strip('"')
            if raw_name in actual_report_cols:
                select_parts.append(f'"{raw_name}" AS {alias}')
        if channel_col:
            select_parts.append("cl.canonical_label AS channel_label")
        select_parts.append("report.file_row_number AS report_row")

        # Push run_file_name extension stripping into SQL
        run_col = r["run_file_name"]
        select_parts.append(f"{run_name_sql(validate_identifier(run_col))} AS run_file_name_clean")

        return select_parts

    def _build_batch_sql(
        self,
        runs: list[str],
        actual_report_cols: set[str],
        channel_col: str | None,
        qvalue_threshold: Optional[float],
    ) -> str:
        """Build a PG batch query with run, channel, and q-value constraints."""
        r = self._resolved_pg
        select_parts = self._batch_select_parts(actual_report_cols, channel_col)

        select_clause = ",\n                ".join(select_parts)

        # Use resolved column names for filtering
        pg_col = r["pg_accessions"]

        # The q-value filter is opt-in (bigbio/qpx#241) and precursor-level, so
        # pg aggregates exactly the rows the feature view keeps. PG-level
        # q-values are carried for every group, never used as a cutoff: a
        # protein FDR is left to downstream tools (bigbio/qpx#342).
        qvalue_filter = ""
        if qvalue_threshold is not None:
            if _PRECURSOR_QVALUE_COL not in actual_report_cols:
                raise ValueError(f"qvalue_threshold requires the DIA-NN report column {_PRECURSOR_QVALUE_COL}")
            qvalue_filter = sql_build(
                "AND report.$qv_col < $threshold",
                qv_col=validate_identifier(_PRECURSOR_QVALUE_COL),
                threshold=str(float(qvalue_threshold)),
            )

        placeholders = ", ".join(f"'{_escape_sql_string(str(run))}'" for run in runs)
        channel_join = ""
        if channel_col:
            channel_join = sql_build(
                """
                JOIN diann_channel_labels cl
                  ON CAST(report.$channel_col AS VARCHAR) = cl.channel_value
                """,
                channel_col=validate_identifier(channel_col),
            )
        stmt = sql_build(
            _BATCH_SQL,
            select_clause=select_clause,
            channel_join=channel_join,
            run_col=validate_identifier(r["run_file_name"]),
            placeholders=placeholders,
            pg_col=validate_identifier(pg_col),
            qvalue_filter=qvalue_filter,
        )
        return stmt

    def _process_batch(
        self,
        report: pa.Table,
        pg_matrix_indexed: pd.DataFrame | None,
        schema: pa.Schema,
        channel_col: str | None = None,
    ) -> pa.Table | None:
        """Aggregate the *report* rows of a batch of runs, as ``_build_batch_sql`` selects them, into natural pg records on *schema*, None when it has none.

        There is one record per (protein group, run, channel). Grouping additionally
        on pg_names/gg_accessions would split a single protein group into multiple
        records when DIA-NN emits inconsistent name/gene annotations across a
        group's precursor rows; those records share the same (pg_accessions,
        grouped_runs, label) identity and would collide on pg_id. Names/genes are
        instead derived within the group (first non-empty in report order), so
        annotation noise no longer splits a group.
        """
        codes = _batch_codes(report, channel_col)
        if codes is None:
            return None
        quantities = {column: _positive(report.column(column)) for column in _QUANTITY_COLUMNS if column in report.column_names}
        groups, channels = self._aggregate(report, codes.row_key, codes.raw_rank, codes.run_rank, codes.label_rank, quantities)
        if channels.num_rows == 0:
            return None

        group_key = groups.column("_key").to_numpy()
        group_run = groups.column("_run").to_numpy()
        runs = len(codes.run_names)
        owner = np.searchsorted(
            group_key * runs + group_run, channels.column("_key").to_numpy() * runs + channels.column("_run").to_numpy()
        )
        self._warn_batch_conflicts(channels, codes, quantities)
        values = {column: _floats(channels.column(column)) for column in _QUANTITY_COLUMNS}
        if pg_matrix_indexed is not None and not channel_col:
            fallback = _matrix_fallback(
                [codes.keys[k] for k in group_key], [codes.run_names[r] for r in group_run], pg_matrix_indexed
            )
            values["lfq"] = np.where(np.isnan(values["lfq"]), fallback[owner], values["lfq"])
        labels = pa.array(codes.labels, pa.string()).take(channels.column("_label").to_numpy())
        columns = {
            **_record_columns(schema, report, groups, channels, codes, owner),
            **_intensity_columns(schema, labels, values),
            "additional_scores": _additional_scores(schema, self._batch_scores(channels)),
        }
        return pa.Table.from_arrays(
            [columns[field.name] if field.name in columns else pa.nulls(channels.num_rows, field.type) for field in schema],
            schema=schema,
        )

    def _warn_batch_conflicts(self, channels: pa.Table, codes: _BatchCodes, quantities: dict[str, np.ndarray]) -> None:
        """Warn about the pg records of *channels* whose report rows disagree on a quantity."""
        conflicts = np.column_stack(
            [pc.fill_null(channels.column(f"_conflict_{column}"), False).to_numpy() for column in _QUANTITY_COLUMNS]
        )
        if not conflicts.any():
            return
        key = channels.column("_key").to_numpy()
        run = channels.column("_run").to_numpy()
        label = channels.column("_label").to_numpy()
        runs, labels = len(codes.run_names), len(codes.labels)
        row_codes = (codes.row_key * runs + codes.run_rank) * labels + codes.label_rank
        channel_codes = (key * runs + run) * labels + label
        self._warn_conflicting_quantities(
            np.where((codes.row_key >= 0) & (codes.label_rank >= 0), row_codes, -1),
            quantities,
            [(channel_codes[i], codes.keys[key[i]], codes.run_names[run[i]]) for i in np.flatnonzero(conflicts.any(axis=1))],
        )

    def _batch_scores(self, channels: pa.Table) -> np.ndarray:
        """The additional scores of each pg record of *channels*, a column per name; the names found are noted."""
        scores = np.column_stack([_floats(channels.column(name)) for name in _ADDITIONAL_SCORES])
        if channels.column("pg_qvalue").null_count < channels.num_rows:
            # The pg_qvalue column takes the CV term of the score of that name in the ontology.
            self._discovered_scores.add("pg_qvalue")
        self._discovered_scores.update(name for name, found in zip(_ADDITIONAL_SCORES, ~np.isnan(scores).all(axis=0)) if found)
        return scores

    def _aggregate(
        self,
        report: pa.Table,
        row_key: np.ndarray,
        raw_rank: np.ndarray,
        run_rank: np.ndarray,
        label_rank: np.ndarray,
        quantities: dict[str, np.ndarray],
    ) -> tuple[pa.Table, pa.Table]:
        """Aggregate the report rows per (protein group, run) and per (protein group, run, channel).

        Rows are keyed by the ranks of their group key, run, producer representation
        and label, -1 where they have none; *quantities* holds each report quantity
        column, NaN where not positive. Both results are ordered by those ranks.
        A pick of a group's first row follows the report's row order.
        """
        rows = report.num_rows
        sequences = _codes(report.column("stripped_sequence"))
        features = _codes(report.column("precursor_id")) if "precursor_id" in report.column_names else sequences
        missing = pa.nulls(rows, pa.float64())
        table = pa.table(
            {
                "_key": row_key,
                "_run": run_rank,
                "_raw": raw_rank,
                "_label": label_rank,
                "_row": np.arange(rows),
                "_order": report.column("report_row"),
                "_has_names": _annotated(report.column("pg_names")),
                "_has_genes": _annotated(report.column("gg_accessions")),
                "_sequence": sequences,
                "_feature": features,
                "_proteotypic": _proteotypic(report.column("proteotypic")),
                **{
                    column: pa.array(quantities[column], from_pandas=True) if column in quantities else missing
                    for column in _QUANTITY_COLUMNS
                },
                **{
                    column: pa.array(_numeric(report.column(column)), from_pandas=True)
                    if column in report.column_names
                    else missing
                    for column in _CHANNEL_SCORES
                },
            }
        )
        self._conn.register(_ROWS_VIEW, table)
        groups = self._conn.sql(_GROUPS_SQL).to_arrow_table()
        channels = self._conn.sql(_CHANNELS_SQL).to_arrow_table()
        self._conn.unregister(_ROWS_VIEW)
        return groups, channels

    def _warn_conflicting_quantities(
        self,
        row_codes: np.ndarray,
        quantities: dict[str, np.ndarray],
        conflicts: list[tuple[int, str, str]],
    ) -> None:
        """Warn for each conflicting (group, run, channel) about each quantity whose positive values disagree.

        *row_codes* gives each report row's channel code, -1 for none; *conflicts*
        holds the code, group key and run of each conflicting channel, in channel
        order; *quantities* holds each report quantity column, NaN where not positive.
        """
        order = np.argsort(row_codes, kind="stable")
        ordered = row_codes[order]
        for code, pg_acc, run_file_name in conflicts:
            rows = order[np.searchsorted(ordered, code, "left") : np.searchsorted(ordered, code, "right")]
            for column, values in quantities.items():
                found = values[rows]
                finite = sorted(set(found[~np.isnan(found)].tolist()))
                if len(finite) > 1:
                    self.logger.warning(
                        "Protein group %s in run %s has conflicting %s values %s; using max (%s) deterministically.",
                        pg_acc,
                        run_file_name,
                        column,
                        finite,
                        finite[-1],
                    )
