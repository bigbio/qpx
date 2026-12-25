"""CDAP Feature adapter -- aggregate PSMs into peptidoform+charge+run features.

CDAP only emits PSM-level files; quantitative features are derived by rolling
up PSMs that share ``(peptidoform, charge, run_file_name)``.  Reporter-ion
intensities are summed per channel across the contributing PSMs; representative
fields (m/z, RT, scan, scores) come from the best PSM (lowest spectral
``Evalue``).  Ambiguous top-ranked identifications remain available in
``psm.parquet`` but are excluded from feature quantification because one MS2
reporter signal cannot be assigned independently to multiple peptide matches.

For LFQ studies (no reporter channels) the ``PrecursorArea`` column from the
best PSM is emitted as a single intensity entry with label ``"LFQ"`` so
label-free consumers can infer the quantification category from QPX labels.
"""

from __future__ import annotations

import re
from typing import Optional

import numpy as np
import pyarrow as pa

from qpx.converters.base import resolve_columns
from qpx.converters.cdap.base_adapter import PEPTIDE_FIELDS, CdapBaseAdapter, int_or_zero, scan_lists
from qpx.converters.cdap.constants import CANONICAL_LABELS, DECOY_PREFIX
from qpx.converters.columnar import BatchColumns, entry_lists, floats, matrix, taken, value_codes
from qpx.converters.mappings import get_field_mappings
from qpx.writers.feature import FeatureWriter

_FEATURE_MAP = get_field_mappings("cdap", "feature")

# Producer-specific feature identity composite (bigbio/qpx#229). CDAP reports one
# feature per precursor per run, so the measured key is just peptidoform + charge +
# run (all in feature.yaml). Passed to FeatureWriter so feature_id hashes exactly
# these columns instead of the schema default.
_FEATURE_IDENTITY_COMPOSITE = ("peptidoform", "charge", "run_file_name")

# Reporter-ion meta column suffixes (per channel prefix) skipped during the
# channel auto-detection.  Channels of interest end with the reporter-ion m/z
# token (e.g. ``-127N``, ``-131C``, or ``114``..``117`` for iTRAQ).
_META_SUFFIX_RE = re.compile(r"(Flags|FractionOfTotalAb|TotalAb)$")


class CdapFeatureAdapter(CdapBaseAdapter):
    """Convert CDAP ``*.psm`` files into ``feature.parquet`` via aggregation.

    Usage::

        with CdapFeatureAdapter() as adapter:
            adapter.convert(
                psm_dir="/data/CPTAC/PDC000440",
                output_path="cdap.feature.parquet",
            )
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._resolved: dict = {}
        self._experiment_type: str = "LFQ"
        self._channel_cols: list[str] = []

    def convert(
        self,
        psm_dir: str,
        output_path: str,
        chunksize: int = 200_000,
        creator: str = "cdap",
    ) -> None:
        """Run the feature aggregation for a single CPTAC study."""
        # Step 1: load all PSM rows for the study.
        self._load_psm_directory(psm_dir)

        # Step 2: detect reporter channels from the header.
        actual_cols = self.get_table_columns("psm")
        self._resolved = resolve_columns(_FEATURE_MAP, actual_cols)
        channel_cols, experiment_type = self._detect_channels(actual_cols)
        self.logger.info("Detected %s experiment with %d reporter channels", experiment_type, len(channel_cols))
        self._experiment_type = experiment_type
        self._channel_cols = channel_cols

        # Step 3: stream aggregated groups via DuckDB SQL.
        agg_sql = self._build_aggregation_sql(actual_cols, channel_cols)

        self.logger.info("Transforming CDAP features ...")
        with FeatureWriter(
            output_path,
            creator=creator,
            identity_composite=_FEATURE_IDENTITY_COMPOSITE,
        ) as writer:
            schema = writer.record_schema
            for batch in self._query_batched(agg_sql, chunksize):
                table = self._feature_table(batch, schema)
                if table is not None:
                    writer.write_record_table(table)

        self.logger.info("CDAP feature conversion complete -> %s", output_path)

    # ------------------------------------------------------------------
    # SQL aggregation: rollup PSMs to (peptidoform, charge, run) groups
    # ------------------------------------------------------------------

    def _build_aggregation_sql(
        self,
        actual_cols: set[str],
        channel_cols: list[str],
    ) -> str:
        """Build a DuckDB SQL query that aggregates PSMs into features.

        The query relies on Python-side per-row helpers for protein parsing,
        modification re-parsing, and intensity ``intensity/ppm`` extraction,
        so it returns row arrays for the aggregated PSMs rather than a single
        canonical value where multiple PSMs disagree. A hash aggregate returns
        its groups in no fixed order: they come out in the order of their keys.
        """
        typed_cols = self._typed_select_columns(actual_cols, channel_cols)
        has_precursor_area = "PrecursorArea" in actual_cols

        agg_cols = self._aggregation_columns(has_precursor_area, channel_cols)

        typed_block = ",\n                ".join(typed_cols)
        agg_block = ",\n            ".join(agg_cols)
        ambiguous_filter = ""
        if "AmbiguousMatch" in actual_cols:
            ambiguous_filter = (
                "AND COALESCE(lower(trim(CAST(\"AmbiguousMatch\" AS VARCHAR))), '') NOT IN ('1', 'true', 't', 'y', 'yes')\n"
            )
        return (
            f"WITH typed AS (\n"
            f"    SELECT\n                {typed_block}\n"
            f"    FROM psm\n"
            f'    WHERE "PeptideSequence" IS NOT NULL '
            f'AND "QueryCharge" IS NOT NULL\n'
            f"    {ambiguous_filter}"
            f"),\n"
            f"ranked AS (\n"
            f"    SELECT *, row_number() OVER (\n"
            f"        PARTITION BY peptide_raw, charge, file_name ORDER BY {self._best_order(has_precursor_area)}\n"
            f"    ) AS best_rank\n"
            f"    FROM typed\n"
            f")\n"
            f"SELECT\n            {agg_block}\n"
            f"FROM ranked\n"
            f"GROUP BY peptide_raw, charge, file_name\n"
            f"ORDER BY peptide_raw, charge, file_name"
        )

    @staticmethod
    def _quote_ident(name: str) -> str:
        """Quote a DuckDB identifier, escaping embedded double quotes."""
        escaped = name.replace('"', '""')
        return f'"{escaped}"'

    @staticmethod
    def _safe_channel_alias(col: str) -> str:
        """Map a reporter-ion column name to a SQL-safe alias."""
        # ``TMT11-127N`` -> ``ch_TMT11_127N``; ``iTRAQ114`` -> ``ch_iTRAQ114``.
        return "ch_" + re.sub(r"[^A-Za-z0-9]+", "_", col)

    # ------------------------------------------------------------------
    # Transformation
    # ------------------------------------------------------------------

    def _feature_table(self, batch: pa.RecordBatch, schema: pa.Schema) -> Optional[pa.Table]:
        """The features of one aggregation batch, built column by column on *schema*; None when no row has a peptide.

        Numeric fields pre-cast to DOUBLE in SQL may be NaN for unparseable
        values, which counts as missing, as for a null.
        """
        found = self._kept_rows(batch, [(["peptide_raw", "charge"], self._peptide)], "CDAP feature")
        if found is None:
            return None
        batch, [(peptides, peptide_values)] = found
        columns = BatchColumns(batch, schema)
        for position, field in enumerate(PEPTIDE_FIELDS):
            values = [value[position] for value in peptide_values]
            columns[field] = taken(values, peptides, columns.types[field])
        self._track_scores([{"modifications": value[2]} for value in peptide_values])
        columns.distinct(
            ("run_file_name", "id_run_file_name"),
            ["file_name"],
            lambda row: (self.strip_run_extension(row["file_name"]),) * 2,
        )
        cells = [tuple(cells) for cells in batch.column("protein_cells").to_pylist()]
        proteins = [self._resolve_proteins(distinct) for distinct in dict.fromkeys(cells)]
        protein_rows = value_codes(cells)
        for position, field in enumerate(("pg_accessions", "anchor_protein", "unique", "is_decoy")):
            columns[field] = taken([protein[position] for protein in proteins], protein_rows, columns.types[field])
        experiment = [{"cv_name": "experiment_type", "cv_value": self._experiment_type}]
        columns.distinct(
            ("cv_params",),
            ["psm_count"],
            lambda row: ([*experiment, {"cv_name": "psm_count", "cv_value": str(int_or_zero(row["psm_count"]))}],),
        )
        columns["scan"] = scan_lists(batch, "best_scan", columns.types["scan"])
        observed_mz = floats(batch, "best_observed_mz")
        columns.add_floats(
            {
                "observed_mz": np.where(np.isnan(observed_mz), 0.0, observed_mz),
                "mass_error_ppm": floats(batch, "best_ppm"),
                "rt": floats(batch, "best_rt"),
            }
        )
        columns["intensities"] = self._intensities(batch, columns.types["intensities"])
        columns["additional_scores"] = self._scores(batch, columns.types["additional_scores"])
        columns["identification_type"] = pa.repeat("direct", batch.num_rows)
        return columns.table()

    # ------------------------------------------------------------------
    # Sub-methods of _feature_table
    # ------------------------------------------------------------------

    def _resolve_proteins(self, protein_cells: tuple) -> tuple[list[dict] | None, str, bool, bool]:
        """Parse a feature's protein cells, best PSM first, deduplicate, and resolve decoy status.

        Returns (pg_accessions, anchor_protein, unique, is_decoy).
        """
        protein_records: list[dict] = []
        seen_accessions: set[str] = set()
        decoy_flags: list[bool] = []
        for cell in protein_cells:
            cell_records, cell_is_decoy = self.parse_protein_cell(cell)
            decoy_flags.append(cell_is_decoy)
            for rec in cell_records:
                if rec["accession"] not in seen_accessions:
                    seen_accessions.add(rec["accession"])
                    protein_records.append(rec)
        is_decoy = bool(decoy_flags) and all(decoy_flags)
        if not is_decoy:
            # A decoy protein that holds the sequence of a target peptide is not a protein it comes from.
            protein_records = [rec for rec in protein_records if not rec["accession"].startswith(DECOY_PREFIX)]

        pg_accessions = [
            {
                "accession": rec["accession"],
                "start": None,
                "end": None,
                "pre": rec.get("pre"),
                "post": rec.get("post"),
            }
            for rec in protein_records
        ] or None
        anchor_protein = protein_records[0]["accession"] if protein_records else ""
        unique = len(protein_records) == 1
        return pg_accessions, anchor_protein, unique, is_decoy

    def _intensities(self, batch: pa.RecordBatch, kind: pa.ListType) -> pa.Array:
        """The reporter-ion intensities of each feature, or the precursor area of an LFQ study; null without either.

        A channel without signal is an identified, unquantified label: CDAP's 0
        is a sentinel, so it becomes a null entry.
        """
        if self._channel_cols:
            names = [self._safe_channel_alias(column) for column in self._channel_cols]
            labels = [CANONICAL_LABELS[column] for column in self._channel_cols]
        elif "best_precursor_area" in batch.schema.names:
            names, labels = ["best_precursor_area"], ["LFQ"]
        else:
            return pa.nulls(batch.num_rows, kind)
        values = matrix([floats(batch, name) for name in names], batch.num_rows)
        values[values == 0] = np.nan
        listed = np.ones(values.shape, dtype=bool)
        return entry_lists(kind, listed, {"label": np.array(labels, dtype=object), "intensity": values})

    _FEATURE_SCORE_DEFS: tuple[tuple[str, str, bool], ...] = (
        ("best_evalue", "msgf_specevalue", False),
        ("best_msgf", "msgf_rawscore", True),
        ("best_denovo", "msgf_denovo_score", True),
        ("best_qvalue", "psm_level_qvalue", False),
        ("best_pep_qvalue", "peptide_level_qvalue", False),
    )

    def _scores(self, batch: pa.RecordBatch, kind: pa.ListType) -> pa.Array:
        """The scores of each feature's best PSM; the names found are noted."""
        names = np.array([name for _, name, _ in self._FEATURE_SCORE_DEFS], dtype=object)
        scores = matrix([floats(batch, column) for column, _, _ in self._FEATURE_SCORE_DEFS], batch.num_rows)
        scored = ~np.isnan(scores)
        self._discovered_scores.update(names[scored.any(axis=0)])
        higher = np.array([higher for _, _, higher in self._FEATURE_SCORE_DEFS], dtype=bool)
        return entry_lists(kind, scored, {"score_name": names, "score_value": scores, "higher_better": higher})

    def _typed_select_columns(self, actual_cols: set[str], channel_cols: list[str]) -> list[str]:
        """Build typed source expressions for aggregation."""
        has_rt = "RTAtPrecursorHalfElution" in actual_cols
        has_precursor_area = "PrecursorArea" in actual_cols

        typed_cols: list[str] = [
            '"PeptideSequence" AS peptide_raw',
            'CAST("QueryCharge" AS INTEGER) AS charge',
            '"FileName" AS file_name',
            '"Protein" AS protein_cell',
            '"ScanNum" AS scan_num',
            'TRY_CAST("QueryPrecursorMz" AS DOUBLE) AS observed_mz',
            'TRY_CAST("OriginalPrecursorMz" AS DOUBLE) AS original_mz',
            'TRY_CAST("PrecursorError(ppm)" AS DOUBLE) AS ppm',
            'TRY_CAST("Evalue" AS DOUBLE) AS evalue',
            'TRY_CAST("MSGFScore" AS DOUBLE) AS msgf',
            'TRY_CAST("DeNovoScore" AS DOUBLE) AS denovo',
            'TRY_CAST("Qvalue" AS DOUBLE) AS qvalue',
            'TRY_CAST("PepQvalue" AS DOUBLE) AS pep_qvalue',
        ]
        typed_cols.append('TRY_CAST("RTAtPrecursorHalfElution" AS DOUBLE) AS rt' if has_rt else "CAST(NULL AS DOUBLE) AS rt")
        if has_precursor_area:
            typed_cols.append('TRY_CAST("PrecursorArea" AS DOUBLE) AS precursor_area')
        # Pre-extract reporter-ion intensities from "value/ppm" format in SQL.
        for col in channel_cols:
            qcol = self._quote_ident(col)
            typed_cols.append(
                f"TRY_CAST(split_part(CAST({qcol} AS VARCHAR), '/', 1) AS DOUBLE) AS {self._safe_channel_alias(col)}"
            )
        return typed_cols

    @staticmethod
    def _best_order(has_precursor_area: bool) -> str:
        """The order of the PSMs of a feature, best first: a total order over every representative field."""
        fields = [
            "evalue ASC NULLS LAST",
            "scan_num ASC NULLS LAST",
            "observed_mz ASC NULLS LAST",
            "rt ASC NULLS LAST",
            "original_mz ASC NULLS LAST",
            "ppm ASC NULLS LAST",
            "msgf ASC NULLS LAST",
            "denovo ASC NULLS LAST",
            "qvalue ASC NULLS LAST",
            "pep_qvalue ASC NULLS LAST",
            "protein_cell ASC NULLS LAST",
        ]
        if has_precursor_area:
            fields.append("precursor_area ASC NULLS LAST")
        return ", ".join(fields)

    def _aggregation_columns(self, has_precursor_area: bool, channel_cols: list[str]) -> list[str]:
        """Build representative and summed feature columns."""
        # Representative fields must all come from the SAME best PSM row --
        # independent ``arg_min`` per column produced a "Frankenstein" record
        # (scan/observed_mz/rt from different PSMs) on tied or NULL Evalue.
        # They are all taken from the PSM ranked first by one total order
        # (``best_rank``), which includes every representative payload field so
        # even PSMs tied on e-value/scan/mz/RT give the same values independently
        # of input order.
        best = "FILTER (WHERE best_rank = 1)"
        agg_cols: list[str] = [
            "peptide_raw",
            "charge",
            "file_name",
            f"first(scan_num) {best} AS best_scan",
            f"first(observed_mz) {best} AS best_observed_mz",
            f"first(original_mz) {best} AS best_original_mz",
            f"first(ppm) {best} AS best_ppm",
            f"first(rt) {best} AS best_rt",
            f"first(evalue) {best} AS best_evalue",
            f"first(msgf) {best} AS best_msgf",
            f"first(denovo) {best} AS best_denovo",
            f"first(qvalue) {best} AS best_qvalue",
            f"first(pep_qvalue) {best} AS best_pep_qvalue",
            "list(protein_cell ORDER BY best_rank) AS protein_cells",
            "count(*) AS psm_count",
        ]
        if has_precursor_area:
            agg_cols.append(f"first(precursor_area) {best} AS best_precursor_area")
        # Summed in value order: a parallel SUM adds in no fixed order, which can change the last bit of a sum.
        for col in channel_cols:
            alias = self._safe_channel_alias(col)
            agg_cols.append(f"list_sum(list_sort(list({alias}))) AS {alias}")
        return agg_cols
