"""CDAP PSM adapter -- *.psm tab-separated files to psm.parquet.

Loads every ``*.psm`` file in a CPTAC study directory into DuckDB and emits
one ``PsmSchema`` record per row.  Reporter-ion intensities are not stored on
PSM rows (PSM schema has no ``intensities`` field); they roll up into the
``feature.parquet`` and ``pg.parquet`` outputs produced by sibling adapters.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pyarrow as pa

from qpx.converters.base import resolve_columns
from qpx.converters.cdap.base_adapter import PEPTIDE_FIELDS, CdapBaseAdapter, scan_lists
from qpx.converters.columnar import BatchColumns, by_distinct, entry_lists, floats, matrix, taken
from qpx.converters.mappings import get_field_mappings
from qpx.converters.utils import safe_float
from qpx.core.files import RUN_FILE_SUFFIX_PATTERN
from qpx.writers.psm import PsmWriter

_PSM_MAP = get_field_mappings("cdap", "psm")

# CV-param columns surfaced as ``cv_params`` on PSM records.  Keys map to the
# QPX-friendly ``cv_name`` used in the output struct.
_CV_PARAM_COLUMNS: dict[str, str] = {
    "AmbiguousMatch": "ambiguous_match",
    "HCDEnergy": "hcd_collision_energy",
    "PrecursorPurity": "precursor_purity",
    "FractionDecomposition": "fraction_decomposition",
    "PhosphoRSPeptide": "phosphors_peptide",
    "FullyLocalized": "fully_localized",
}

# Score columns surfaced as ``additional_scores``.  ``higher_better`` follows
# the MS-GF+ documentation -- raw scores ascend, statistical metrics descend.
_SCORE_COLUMNS: tuple[tuple[str, str, bool], ...] = (
    ("DeNovoScore", "msgf_denovo_score", True),
    ("MSGFScore", "msgf_rawscore", True),
    ("Evalue", "msgf_specevalue", False),
    ("Qvalue", "psm_level_qvalue", False),
    ("PepQvalue", "peptide_level_qvalue", False),
)
# The names of the additional scores, in their order on a PSM, and whether higher is better.
_SCORE_NAMES = np.array([name for _, name, _ in _SCORE_COLUMNS] + ["parent_ion_fraction"], dtype=object)
_HIGHER_BETTER = np.array([higher for _, _, higher in _SCORE_COLUMNS] + [True], dtype=bool)


def _parent_ion_fraction(purity) -> float | None:
    """The fraction from a ``PrecursorPurity`` cell: percentages as ``first,second``, of which the first is the PSM's."""
    if purity is None or purity == "":
        return None
    first = safe_float(str(purity).split(",", maxsplit=1)[0])
    return None if first is None else first / 100.0


class CdapPsmAdapter(CdapBaseAdapter):
    """Convert CDAP ``*.psm`` files into ``psm.parquet``.

    Usage::

        with CdapPsmAdapter() as adapter:
            adapter.convert(
                psm_dir="/data/CPTAC/PDC000440",
                output_path="cdap.psm.parquet",
            )
    """

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self._resolved: dict = {}

    def convert(
        self,
        psm_dir: str,
        output_path: str,
        chunksize: int = 500_000,
        creator: str = "cdap",
    ) -> None:
        """Run the PSM conversion for a single CPTAC study directory.

        Args:
            psm_dir: Directory containing ``*.psm`` files for one study.
            output_path: Destination ``psm.parquet`` path.
            chunksize: Rows per DuckDB→pandas batch.
            creator: Creator tag stored in the Parquet metadata.
        """
        # Step 1: load every .psm into one DuckDB table.
        self._load_psm_directory(psm_dir)

        # Step 2: resolve column mappings against the actual header.
        actual_cols = self.get_table_columns("psm")
        self._resolved = resolve_columns(_PSM_MAP, actual_cols)

        # Step 3: build a SQL projection that pre-casts numerics and computes
        # simple derived columns so the Python row loop does minimal work.
        sql = self._build_typed_sql(actual_cols)

        # Step 4: stream batches, each built column by column.
        self.logger.info("Transforming CDAP PSMs ...")
        with PsmWriter(output_path, creator=creator) as writer:
            schema = writer.record_schema
            for batch in self._query_batched(sql, chunksize):
                table = self._psm_table(batch, schema)
                if table is not None:
                    writer.write_record_table(table)

        self.logger.info("CDAP PSM conversion complete -> %s", output_path)

    def _build_typed_sql(self, actual_cols: set[str]) -> str:
        """Build a SQL SELECT that pre-casts all numeric/string columns."""
        r = self._resolved
        has_rt = "RTAtPrecursorHalfElution" in actual_cols

        cols: list[str] = [
            f'"{r.get("peptide_raw", "PeptideSequence")}" AS peptide_raw',
            f'CAST("{r.get("charge", "QueryCharge")}" AS INTEGER) AS charge',
            f"regexp_replace(\"{r.get('run_file_name', 'FileName')}\", '{RUN_FILE_SUFFIX_PATTERN}', '') AS run_file_name",
            # Scan as integer
            f'TRY_CAST("{r.get("scan", "ScanNum")}" AS INTEGER) AS scan_num',
            # All numeric fields pre-cast to DOUBLE
            f'TRY_CAST("{r.get("observed_mz", "QueryPrecursorMz")}" AS DOUBLE) AS observed_mz',
            'TRY_CAST("OriginalPrecursorMz" AS DOUBLE) AS original_mz',
            f'TRY_CAST("{r.get("mass_error_ppm", "PrecursorError(ppm)")}" AS DOUBLE) AS mass_error_ppm',
            'TRY_CAST("RTAtPrecursorHalfElution" AS DOUBLE) AS rt' if has_rt else "CAST(NULL AS DOUBLE) AS rt",
            # Protein cell kept as string for Python-side regex parsing
            f'"{r.get("protein", "Protein")}" AS protein_cell',
        ]
        # Score columns
        for col, _, _ in _SCORE_COLUMNS:
            if col in actual_cols:
                cols.append(f'TRY_CAST("{col}" AS DOUBLE) AS "{col}"')
            else:
                cols.append(f'CAST(NULL AS DOUBLE) AS "{col}"')
        # CV param columns (keep as strings)
        for col in _CV_PARAM_COLUMNS:
            if col in actual_cols:
                cols.append(f'"{col}"')

        return f"SELECT\n    {','.join(chr(10) + '    ' + c for c in cols)}\nFROM psm"

    # ------------------------------------------------------------------
    # Transformation
    # ------------------------------------------------------------------

    def _psm_table(self, batch: pa.RecordBatch, schema: pa.Schema) -> Optional[pa.Table]:
        """The PSMs of one batch, built column by column on *schema*; None when no row has a peptide.

        Fields read from text columns are worked out once per distinct value of
        those columns; the numbers are computed as arrays. Columns pre-cast to
        DOUBLE in SQL may still hold NaN for unparseable values, which counts as
        missing, as for a null.
        """
        found = self._kept_rows(batch, [(["peptide_raw", "charge"], self._peptide)], "CDAP PSM")
        if found is None:
            return None
        batch, [(peptides, peptide_values)] = found
        columns = BatchColumns(batch, schema)
        for position, field in enumerate(PEPTIDE_FIELDS):
            values = [value[position] for value in peptide_values]
            columns[field] = taken(values, peptides, columns.types[field])
        self._track_scores([{"modifications": value[2]} for value in peptide_values])
        columns.distinct(("run_file_name",), ["run_file_name"], lambda row: (row["run_file_name"] or "",))
        columns.distinct(("protein_accessions", "is_decoy"), ["protein_cell"], _proteins)
        cv_columns = [column for column in _CV_PARAM_COLUMNS if column in batch.schema.names]
        columns.distinct(("cv_params",), cv_columns, lambda row: (self._extract_cv_params(row) or None,))
        columns["scan"] = scan_lists(batch, "scan_num", columns.types["scan"])
        observed_mz = floats(batch, "observed_mz")
        columns.add_floats(
            {
                "observed_mz": np.where(np.isnan(observed_mz), 0.0, observed_mz),
                "mass_error_ppm": floats(batch, "mass_error_ppm"),
                "rt": floats(batch, "rt"),
            }
        )
        columns["additional_scores"] = self._scores(batch, columns.types["additional_scores"])
        return columns.table()

    def _scores(self, batch: pa.RecordBatch, kind: pa.ListType) -> pa.Array:
        """The MS-GF+ scores of a batch's PSMs and the fraction of their precursor; the names found are noted."""
        if "PrecursorPurity" in batch.schema.names:
            purities, values = by_distinct(batch, ["PrecursorPurity"], lambda row: _parent_ion_fraction(row["PrecursorPurity"]))
            purity = np.array(values, dtype=np.float64)[purities]
        else:
            purity = np.full(batch.num_rows, np.nan)
        scores = matrix([floats(batch, column) for column, _, _ in _SCORE_COLUMNS] + [purity], batch.num_rows)
        scored = ~np.isnan(scores)
        self._discovered_scores.update(_SCORE_NAMES[scored.any(axis=0)])
        return entry_lists(kind, scored, {"score_name": _SCORE_NAMES, "score_value": scores, "higher_better": _HIGHER_BETTER})

    def _extract_cv_params(self, row: dict) -> list[dict]:
        """Extract CV params from string columns."""
        params: list[dict] = []
        for col, cv_name in _CV_PARAM_COLUMNS.items():
            value = row.get(col)
            if value is not None and value != "" and str(value) != "nan":
                params.append({"cv_name": cv_name, "cv_value": str(value)})
        return params


def _proteins(row: dict) -> tuple[Optional[list[str]], bool]:
    """The accessions of a ``Protein`` cell, None without any, and whether all of them are decoys."""
    records, is_decoy = CdapBaseAdapter.parse_protein_cell(row["protein_cell"])
    return [record["accession"] for record in records] or None, is_decoy
