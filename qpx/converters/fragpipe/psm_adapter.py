"""FragPipe PSM adapter -- psm.tsv to psm.parquet.

Loads a FragPipe ``psm.tsv`` into DuckDB, transforms via SQL into
``PsmSchema``, and streams results through ``PsmWriter``.

Key schema changes:
    - ``precursor_charge`` (int32) -> ``charge`` (int16)
    - ``is_decoy`` (int32, 0/1) -> ``is_decoy`` (bool)
    - ``scan`` (string) -> ``scan`` (list<int32>)
    - ``source_file`` -> ``run_file_name``
"""

from __future__ import annotations

import logging
from typing import Callable, Optional, Tuple

import numpy as np
import pyarrow as pa

from qpx.converters.base import BaseConverter, resolve_columns
from qpx.converters.columnar import BatchColumns, entry_lists, floats, matrix, optional_int, taken
from qpx.converters.fragpipe.constants import (
    is_decoy_accession,
    name_glycan,
    place_mass_shift,
    protein_accessions,
    ptmprophet_columns,
    ptmprophet_sites,
    to_proforma,
    unassigned_mass_shift,
)
from qpx.converters.localization import localize_modifications
from qpx.converters.mappings import get_field_mappings
from qpx.converters.ptm import compute_precursor_mz, from_proforma
from qpx.converters.utils import safe_float
from qpx.core.lazy_pandas import pd
from qpx.core.scores import normalize_score_name
from qpx.core.sql import escape_path, sql_build
from qpx.writers.psm import PsmWriter

logger = logging.getLogger(__name__)

# Derive field map from central YAML mappings
_PSM_MAP = get_field_mappings("fragpipe", "psm")
# Search scores: source column, score name and direction, in the order a PSM lists them.
_SCORES = (
    ("Hyperscore", normalize_score_name("MSFragger:Hyperscore"), True),
    ("Expectation", normalize_score_name("MSFragger:Expectation"), False),
    # The precursor's share of the ion abundance in the isolation window
    ("Purity", "parent_ion_fraction", True),
    # Glycan assignment of PTM-Shepherd
    ("Glycan Score", "glycan_score", True),
    ("Glycan q-value", "glycan_qvalue", False),
)
# The cv_params of a PSM: source column and name.
_CV_PARAMS = (("Number of Enzymatic Termini", "number_of_enzymatic_termini"),)


def parse_spectrum_id(identifier: str) -> Tuple[str, int]:
    """Parse FragPipe Spectrum identifier into (source_file, scan_number), a scan of 0 when it does not parse.

    Format: ``<source_file>.<scan>.<scan>.<charge>``, where the name of the source file may hold dots.
    """
    tokens = str(identifier or "").rsplit(".", 3)
    source_file = tokens[0]
    scan_number = 0
    if len(tokens) >= 2:
        try:
            scan_number = int(tokens[1].lstrip("0") or "0")
        except ValueError:
            pass
    return source_file, scan_number


class FragPipePsmAdapter(BaseConverter):
    """Convert FragPipe ``psm.tsv`` to ``psm.parquet``.

    Usage::

        with FragPipePsmAdapter() as adapter:
            adapter.convert(
                psm_path="psm.tsv",
                output_path="psm.parquet",
            )
    """

    # Site-probability columns of the current batch.
    _ptmprophet_columns: list[tuple[str, float]] = []

    def convert(
        self,
        psm_path: str,
        output_path: str,
        chunksize: int = 500_000,
        creator: str = "fragpipe",
    ) -> None:
        """Run the psm.tsv -> psm.parquet conversion.

        Args:
            psm_path: Path to FragPipe ``psm.tsv``.
            output_path: Destination Parquet path.
            chunksize: Rows per batch.
            creator: Creator tag in Parquet metadata.
        """
        # Step 1: Load psm.tsv into DuckDB
        self._load_psm_tsv(psm_path)

        # Step 2: Resolve column mappings against actual input columns
        actual_cols = {
            c[0]
            for c in self._conn.execute(
                "SELECT column_name FROM information_schema.columns WHERE table_name='fragpipe_psms'"
            ).fetchall()
        }
        self._resolved = resolve_columns(_PSM_MAP, actual_cols)

        # Step 3: Stream and transform
        self.logger.info("Transforming FragPipe PSMs ...")

        with PsmWriter(output_path, creator=creator, struct_tables="fragpipe") as writer:
            schema = writer.record_schema
            for batch in self._query_batched("SELECT * FROM fragpipe_psms", chunksize):
                table = self._psm_table(batch, schema)
                if table is not None:
                    writer.write_record_table(table)

        self.logger.info(f"FragPipe PSM conversion complete -> {output_path}")

    # ------------------------------------------------------------------
    # Data loading
    # ------------------------------------------------------------------

    def _load_psm_tsv(self, path: str) -> None:
        """Load FragPipe psm.tsv into DuckDB."""
        # PSMs are loaded, and written, in the order of the file's lines.
        self._conn.execute("SET preserve_insertion_order=true")
        self._conn.execute(
            sql_build(
                """CREATE TABLE fragpipe_psms AS
            SELECT * FROM read_csv_auto('$path',
                delim='\t', header=true, auto_detect=true)""",
                path=escape_path(path),
            )
        )
        count = self._conn.execute("SELECT COUNT(*) FROM fragpipe_psms").fetchall()[0][0]
        self.logger.info(f"Loaded {count:,} FragPipe PSM rows")

    # ------------------------------------------------------------------
    # Transform
    # ------------------------------------------------------------------

    def _psm_table(self, batch: pa.RecordBatch, schema: pa.Schema) -> Optional[pa.Table]:
        """The PSMs of a batch of psm.tsv rows on *schema*."""
        self._ptmprophet_columns = ptmprophet_columns(batch.schema.names)
        found = self._kept_rows(batch, self._row_groups(), "FragPipe PSM")
        if found is None:
            return None
        batch, [(peptides, peptide_values), (annotations, annotation_values)] = found
        columns = BatchColumns(batch, schema)
        types = columns.types
        fields = ("sequence", "charge", "peptidoform", "modifications", "modification_candidates", "calculated_mz")
        for position, field in enumerate(fields):
            columns[field] = taken([value[position] for value in peptide_values], peptides, types[field])
        for position, field in enumerate(("missed_cleavages", "cv_params")):
            columns[field] = taken([value[position] for value in annotation_values], annotations, types[field])
        self._track_scores([{"modifications": value[3]} for value in peptide_values])
        protein = self._resolved.get("pg_accessions", "Protein")
        columns.distinct(
            ("protein_accessions", "is_decoy"),
            [protein, "Mapped Proteins"],
            lambda row: (
                protein_accessions(row.get(protein), row.get("Mapped Proteins")) or None,
                is_decoy_accession(row.get(protein)),
            ),
        )
        columns.distinct(("run_file_name", "scan"), ["Spectrum"], _spectrum)
        calculated = np.array([np.nan if value[5] is None else value[5] for value in peptide_values], dtype=np.float64)
        columns.add_floats(self._spectrum_numbers(batch, calculated[peptides]))
        columns["additional_scores"] = self._scores(batch, types["additional_scores"])
        return columns.table()

    def _row_groups(self) -> list[tuple[list[str], Callable[[dict], object]]]:
        """The groups of _kept_rows: the columns of a PSM's peptide, and those of its annotations."""
        r = self._resolved
        peptide = [
            r.get("sequence", "Peptide"),
            r.get("charge", "Charge"),
            r.get("calculated_mz", "Calculated M/Z"),
            "Assigned Modifications",
            "Calculated Peptide Mass",
            "Delta Mass",
            "MSFragger Localization",
            "Total Glycan Composition",
            *(column for column, _ in self._ptmprophet_columns),
        ]
        return [(peptide, self._peptide), (["Number of Missed Cleavages", *(column for column, _ in _CV_PARAMS)], _annotations)]

    def _spectrum_numbers(self, batch: pa.RecordBatch, calculated: np.ndarray) -> dict[str, np.ndarray]:
        """The m/z, mass error, retention time, PEP, ion mobility and compensation voltage of each PSM, NaN for none."""
        r = self._resolved
        names = batch.schema.names
        observed = floats(
            batch, "Calibrated Observed M/Z" if "Calibrated Observed M/Z" in names else r.get("observed_mz", "Observed M/Z")
        )
        # Mass error from the observed and the calculated m/z, both known and not zero.
        known = (observed != 0) & (calculated != 0) & ~np.isnan(observed) & ~np.isnan(calculated)
        mass_error = np.full(batch.num_rows, np.nan)
        mass_error[known] = 1e6 * (observed[known] - calculated[known]) / calculated[known]
        # PeptideProphet Probability ("Probability" in FragPipe 22) as 1 - probability
        probability = floats(batch, "PeptideProphet Probability" if "PeptideProphet Probability" in names else "Probability")
        return {
            "observed_mz": observed,
            # FragPipe Retention is already in seconds
            "rt": floats(batch, r.get("rt", "Retention")),
            "posterior_error_probability": np.where(probability <= 1.0, 1.0 - probability, probability),
            "mass_error_ppm": mass_error,
            "ion_mobility": floats(batch, "Ion Mobility"),
            "compensation_voltage": floats(batch, "Compensation Voltage"),
        }

    def _scores(self, batch: pa.RecordBatch, kind: pa.ListType) -> pa.Array:
        """The search scores of each PSM, in _SCORES order; null where it has none."""
        scores = matrix([floats(batch, column) for column, _, _ in _SCORES], batch.num_rows)
        keep = ~np.isnan(scores)
        self._discovered_scores.update(name for (_, name, _), present in zip(_SCORES, keep.any(axis=0)) if present)
        return entry_lists(
            kind,
            keep,
            {
                "score_name": np.array([name for _, name, _ in _SCORES], dtype=object),
                "score_value": scores,
                "higher_better": np.array([higher for _, _, higher in _SCORES], dtype=bool),
            },
        )

    def _peptide(self, row: dict) -> tuple:
        """Sequence, charge, peptidoform, modifications, candidate sites and calculated m/z of a PSM."""
        r = self._resolved
        sequence = str(row.get(r.get("sequence", "Peptide"), ""))
        charge = int(row.get(r.get("charge", "Charge"), 0))
        peptidoform, modifications, candidates = self._psm_modifications(row, sequence)
        # Calculated M/Z lacks the mass shift, and a glycan PTM-Shepherd only added to Assigned Modifications
        calculated_mz = compute_precursor_mz(peptidoform, charge) or safe_float(row.get(r.get("calculated_mz", "Calculated M/Z")))
        return sequence, charge, peptidoform, modifications, candidates, calculated_mz

    def _psm_modifications(self, row: dict, sequence: str) -> tuple:
        """Peptidoform, modifications and candidates from Assigned Modifications, any mass shift and PTMProphet."""
        assigned_mods_raw = row.get("Assigned Modifications")
        assigned_mods = str(assigned_mods_raw) if pd.notna(assigned_mods_raw) and assigned_mods_raw else ""
        peptidoform = to_proforma(assigned_mods, sequence)
        candidates = None
        shift = unassigned_mass_shift(
            assigned_mods,
            sequence,
            safe_float(row.get("Calculated Peptide Mass")),
            safe_float(row.get("Delta Mass")),
        )
        if shift is not None:
            peptidoform, candidates = place_mass_shift(assigned_mods, sequence, shift, row.get("MSFragger Localization"))
        _, modifications = from_proforma(peptidoform, sequence, meta=None)
        modifications, localized = localize_modifications(
            modifications,
            sequence,
            ptmprophet_sites(row, self._ptmprophet_columns, sequence),
            first_group=2 if candidates else 1,
        )
        candidates = [*(candidates or []), *(localized or [])] or None
        return peptidoform, name_glycan(modifications, row.get("Total Glycan Composition")), candidates


def _spectrum(row: dict) -> tuple:
    """The run and the scan, if any, of a PSM's Spectrum."""
    run_file_name, scan_number = parse_spectrum_id(str(row.get("Spectrum", "")))
    return run_file_name, [scan_number] if scan_number > 0 else []


def _annotations(row: dict) -> tuple:
    """Missed cleavages and cv_params of a PSM."""
    params = [
        {"cv_name": name, "cv_value": str(int(row.get(column)))} for column, name in _CV_PARAMS if pd.notna(row.get(column))
    ]
    return optional_int(row.get("Number of Missed Cleavages")), params or None
