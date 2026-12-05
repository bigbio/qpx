"""MaxQuant PSM adapter -- msms.txt to psm.parquet.

Loads ``msms.txt`` into DuckDB, transforms via SQL into ``PsmSchema``,
and streams results through ``PsmWriter``.

Key schema changes:
    - ``reference_file_name`` -> ``run_file_name``  (Raw file column)
    - ``precursor_charge`` (int32) -> ``charge`` (int16)
    - ``is_decoy`` (int32, 0/1) -> ``is_decoy`` (bool)
    - ``scan`` (string) -> ``scan`` (list<int32>)
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional

import numpy as np
import pyarrow as pa

from qpx.converters.base import resolve_columns
from qpx.converters.columnar import BatchColumns, by_distinct, entry_lists, floats, matrix, optional_int, scan_lists, taken
from qpx.converters.localization import localize_modifications
from qpx.converters.mappings import get_field_mappings
from qpx.converters.maxquant.base_adapter import MaxQuantBaseAdapter
from qpx.converters.maxquant.constants import (
    MQ_LABEL_LETTERS,
    LabelMods,
    localization_columns,
    localization_sites,
    summary_label_mods,
    to_proforma,
)
from qpx.converters.maxquant.evidence_fields import peak_annotations
from qpx.converters.maxquant.silac import multiplet_labels
from qpx.converters.ptm import from_proforma
from qpx.converters.utils import mq_flag_to_bool
from qpx.core.lazy_pandas import pd
from qpx.core.sql import sql_build, validate_identifier
from qpx.writers.psm import PsmWriter

logger = logging.getLogger(__name__)

# Derive expected columns from central mappings
_PSM_MAP = get_field_mappings("maxquant", "psm")

_SECONDS_PER_MINUTE = 60.0
_SCORE_NAMES = ("andromeda_score", "andromeda_delta_score", "parent_ion_fraction")
# The msms.txt columns of the cv_params.
_CV_COLUMNS = ("Fragmentation", "Mass analyzer", "Type")
# The fragment peaks, read for the spectral arrays only.
_PEAK_COLUMNS = ("Masses", "Intensities", "Matches")
# The largest msms.txt columns, which no PSM field reads; lower-cased, as their case varies across MaxQuant versions.
_UNREAD_COLUMNS = frozenset(
    ("mass deviations [da]", "mass deviations [ppm]", "all scores", "all sequences", "all modified sequences", "protein names")
)


def _charge(value) -> int:
    """A PSM's charge, 0 when missing."""
    return int(value) if pd.notna(value) else 0


def _cv_params(row: dict) -> Optional[list[dict]]:
    """The fragmentation, mass analyzer and type of a msms.txt row; None without any."""
    params = []
    for column in _CV_COLUMNS:
        value = row.get(column)
        if pd.notna(value) and value:
            params.append({"cv_name": column.lower(), "cv_value": str(value)})
    return params or None


class MaxQuantPsmAdapter(MaxQuantBaseAdapter):
    """Convert MaxQuant ``msms.txt`` to ``psm.parquet``.

    ``psm.feature_id`` is filled from ``Evidence ID`` when the feature view's
    ids are passed to :meth:`convert`. A SILAC PSM carries the label of its
    ``Labeling state`` and that label's modifications.

    Usage::

        with MaxQuantPsmAdapter() as adapter:
            adapter.convert(
                msms_path="msms.txt",
                output_path="psm.parquet",
            )
    """

    # Site-probability columns of the current batch.
    _localization_columns: list[tuple[str, str]] = []

    _evidence_feature_ids: dict[int, int] = {}
    # Whether load_msms kept the spectral arrays.
    _spectral_data = False
    # Raw file -> (label, label modifications) of each SILAC labeling state.
    _states: dict[str, tuple[tuple[str, LabelMods], ...]] = {}

    def convert(
        self,
        msms_path: str,
        output_path: str,
        chunksize: int = 500_000,
        spectral_data: bool = False,
        creator: str = "maxquant",
        sdrf_path: Optional[str] = None,
        evidence_feature_ids: Optional[dict[int, int]] = None,
    ) -> None:
        """Run the msms.txt -> psm.parquet conversion.

        Args:
            msms_path: Path to MaxQuant ``msms.txt``.
            output_path: Destination Parquet path.
            chunksize: Rows per batch.
            spectral_data: Whether to include spectral arrays.
            creator: Creator tag in Parquet metadata.
            sdrf_path: Optional SDRF file declaring fixed modifications and labels.
            evidence_feature_ids: evidence.txt ``id`` -> feature_id of the
                feature view written alongside, linking each PSM through its
                ``Evidence ID``.
        """
        self.load_msms(msms_path, spectral_data)
        self.convert_loaded(msms_path, output_path, chunksize, creator, sdrf_path, evidence_feature_ids)

    def convert_loaded(
        self,
        msms_path: str,
        output_path: str,
        chunksize: int = 500_000,
        creator: str = "maxquant",
        sdrf_path: Optional[str] = None,
        evidence_feature_ids: Optional[dict[int, int]] = None,
    ) -> None:
        """:meth:`convert` the msms.txt that :meth:`load_msms` has loaded, with its spectral arrays if it kept them."""
        self._fixed = self._fixed_mods(sdrf_path, msms_path)
        self._evidence_feature_ids = evidence_feature_ids or {}

        # Step 2: Resolve column mappings against actual input columns
        actual_cols = {
            c[0]
            for c in self._conn.execute("SELECT column_name FROM information_schema.columns WHERE table_name='msms'").fetchall()
        }
        self._resolved = resolve_columns(_PSM_MAP, actual_cols)
        self._states = self._labeling_states(msms_path, actual_cols, sdrf_path)
        self._drop_duplicate_psms()

        # Step 3: Stream and transform
        self.logger.info("Transforming MaxQuant PSMs ...")

        # Rows in msms.txt order, which the parallel load does not keep.
        query = sql_build("SELECT * FROM msms $order", order='ORDER BY "id"' if "id" in actual_cols else "")
        with PsmWriter(output_path, creator=creator, struct_tables="maxquant") as writer:
            schema = writer.record_schema
            for batch in self._query_batched(query, chunksize):
                table = self._psm_table(batch, self._spectral_data, schema)
                if table is not None:
                    writer.write_record_table(table)
            if self._spectral_data:
                writer.add_footer_metadata({b"spectrum_content": b"matched_peaks"})

        self.logger.info(f"MaxQuant PSM conversion complete -> {output_path}")

    def _labeling_states(self, msms_path: str, columns: set[str], sdrf_path: Optional[str]) -> dict:
        """``Raw file`` -> ``(label, label modifications)`` of each SILAC labeling state.

        SILAC ``msms.txt`` has a ``Labeling state`` column; the labels of each
        state are in the ``summary.txt`` MaxQuant writes beside it.
        """
        run_labels, experiment_type, _ = self._load_sdrf(sdrf_path)
        if "Labeling state" not in columns:
            if experiment_type == "SILAC":
                raise ValueError("The SDRF declares SILAC labels, but msms.txt has no Labeling state column")
            return {}
        summary_path = Path(msms_path).with_name("summary.txt")
        label_mods = summary_label_mods(summary_path)
        if not label_mods:
            raise ValueError(f"SILAC msms.txt needs MaxQuant's summary.txt beside it for the label definitions: {summary_path}")
        # A SILAC pair is "L"/"H", a triplet "L"/"M"/"H".
        letters = {run: "LH" if len(states) == 2 else MQ_LABEL_LETTERS[: len(states)] for run, states in label_mods.items()}
        labels = multiplet_labels("".join(letters.values()), run_labels, experiment_type)
        return {
            run: tuple((labels[letter], mods) for letter, mods in zip(letters[run], states)) for run, states in label_mods.items()
        }

    def _psm_label(self, row: dict) -> tuple[Optional[str], LabelMods]:
        """The SILAC label and label modifications of a PSM; none when its labeling state is unknown (-1)."""
        state = row.get("Labeling state")
        if not self._states or pd.isna(state) or state < 0:
            return None, ()
        return self._states[str(row.get(self._resolved.get("run_file_name", "Raw file")))][int(state)]

    # ------------------------------------------------------------------
    # Data loading
    # ------------------------------------------------------------------

    def load_msms(self, path: str, spectral_data: bool) -> None:
        """Load msms.txt into DuckDB without the large columns no field reads, which are then neither parsed nor held."""
        unread = ", ".join(f"'{name}'" for name in sorted(_UNREAD_COLUMNS))
        peaks = ", ".join(f"'{name}'" for name in _PEAK_COLUMNS)
        self._spectral_data = spectral_data
        kept = f"lower(c) NOT IN ({unread})" + ("" if spectral_data else f" AND c NOT IN ({peaks})")
        self._conn.execute(
            sql_build(
                "CREATE TABLE msms AS SELECT COLUMNS(lambda c: $kept) "
                "FROM read_csv_auto($1, header=true, auto_detect=true, delim='\t', null_padding=true)",
                kept=kept,
            ),
            [path],
        )
        count = self._conn.execute("SELECT COUNT(*) FROM msms").fetchall()[0][0]
        self.logger.info(f"Loaded {count:,} MaxQuant PSM rows from msms.txt")

    def _drop_duplicate_psms(self) -> None:
        """Keep one msms.txt row per PSM identity: the one of lowest PEP, then of lowest ``id``.

        MaxQuant can report a spectrum twice for one peptide, as MULTI-MSMS and as
        MULTI-SECPEP of unknown labeling state. The two have one identity when the
        label of the first has no modifications.
        """
        r = self._resolved
        key = [
            validate_identifier(r.get(field, column))
            for field, column in (
                ("run_file_name", "Raw file"),
                ("scan", "Scan number"),
                ("modified_sequence", "Modified sequence"),
                ("charge", "Charge"),
            )
        ]
        source, params = "msms", []
        # The labeling states whose label modifications are in the peptidoform.
        labelled = [(run, state) for run, states in self._states.items() for state, (_, mods) in enumerate(states) if mods]
        if labelled:
            source = sql_build(
                "msms LEFT JOIN (SELECT unnest(?) AS labelled_run, unnest(?) AS labelled_state) "
                'ON labelled_run = CAST($run AS VARCHAR) AND labelled_state = "Labeling state"',
                run=key[0],
            )
            params = [[run for run, _ in labelled], [state for _, state in labelled]]
            key.append("labelled_state")
        keys = ", ".join(key)
        if not self._conn.execute(
            sql_build("SELECT count(*) > count(DISTINCT ($keys)) FROM $source", keys=keys, source=source), params
        ).fetchall()[0][0]:
            return
        ((dropped,),) = self._conn.execute(
            sql_build(
                'DELETE FROM msms WHERE "id" IN (SELECT "id" FROM $source '
                'QUALIFY row_number() OVER (PARTITION BY $keys ORDER BY $pep NULLS LAST, "id") > 1)',
                source=source,
                keys=keys,
                pep=validate_identifier(r.get("posterior_error_probability", "PEP")),
            ),
            params,
        ).fetchall()
        self.logger.warning(
            "Dropped %d msms.txt row(s) repeating the run, scan, modified sequence and charge of another row; "
            "kept the row of lowest PEP",
            dropped,
        )

    # ------------------------------------------------------------------
    # Transform
    # ------------------------------------------------------------------

    def _psm_table(self, batch: pa.RecordBatch, spectral_data: bool, schema: pa.Schema) -> Optional[pa.Table]:
        """The PSMs of one msms.txt batch, built column by column on *schema*; None when no row has a peptidoform.

        Fields read from text columns are worked out once per distinct combination
        of those columns; the numbers are computed as arrays.
        """
        r = self._resolved
        self._localization_columns = localization_columns(batch.schema.names)
        found = self._psm_identities(batch)
        if found is None:
            return None
        batch, identities, identity_values = found
        columns = BatchColumns(batch, schema)
        calculated_mz = self._peptide_columns(columns, identities, identity_values)
        run = r.get("run_file_name", "Raw file")
        columns.distinct(("run_file_name",), [run], lambda row: (str(row.get(run, "")),))
        decoy = r.get("is_decoy", "Reverse")
        # MaxQuant uses '+' for Reverse
        columns.distinct(("is_decoy",), [decoy], lambda row: (mq_flag_to_bool(row.get(decoy, "")),))
        columns.distinct(("protein_accessions",), ["Proteins"], lambda row: (self._protein_list(row.get("Proteins")) or None,))
        missed = r.get("missed_cleavages", "Missed cleavages")
        columns.distinct(("missed_cleavages",), [missed], lambda row: (optional_int(row.get(missed)),))
        columns.distinct(("cv_params",), _CV_COLUMNS, lambda row: (_cv_params(row),))
        columns["scan"] = scan_lists(batch, r.get("scan", "Scan number"), columns.types["scan"])
        columns.add_floats(self._psm_numbers(batch, calculated_mz))
        columns["additional_scores"] = self._psm_scores(batch, columns.types["additional_scores"])
        if self._evidence_feature_ids and "Evidence ID" in batch.schema.names:
            columns["feature_id"] = self._feature_ids(batch, columns.types["feature_id"])
        if spectral_data:
            columns.update(self._spectral_columns(batch, columns.types))
        return columns.table()

    def _psm_identities(self, batch: pa.RecordBatch) -> Optional[tuple[pa.RecordBatch, np.ndarray, list]]:
        """The rows of *batch* with a peptidoform, each one's index among the distinct identities, and those.

        None when no row has a peptidoform.
        """
        r = self._resolved
        identity_columns = [
            r.get("sequence", "Sequence"),
            r.get("modified_sequence", "Modified sequence"),
            *(column for column, _ in self._localization_columns),
            *(("Labeling state", r.get("run_file_name", "Raw file")) if self._states else ()),
        ]
        identities, identity_values = by_distinct(batch, identity_columns, self._psm_identity)
        kept = np.array([identity is not None for identity in identity_values], dtype=bool)[identities]
        if not kept.all():
            batch, identities = batch.filter(pa.array(kept)), identities[kept]
            if not batch.num_rows:
                return None
        return batch, identities, identity_values

    def _peptide_columns(self, columns: BatchColumns, identities: np.ndarray, identity_values: list) -> np.ndarray:
        """Fill the peptide, label and charge fields of a batch's PSMs; returns their theoretical m/z."""
        identity_fields = ("sequence", "peptidoform", "modifications", "modification_candidates", "label")
        for position, field in enumerate(identity_fields):
            values = [None if identity is None else identity[position] for identity in identity_values]
            columns[field] = taken(values, identities, columns.types[field])
        self._track_scores([{"modifications": identity[2]} for identity in identity_values if identity is not None])
        charge = self._resolved.get("charge", "Charge")
        charges, charge_values = columns.distinct(("charge",), [charge], lambda row: (_charge(row.get(charge)),))
        return self._precursor_mz(
            columns.batch,
            ([None if identity is None else identity[1] for identity in identity_values], identities),
            ([value[0] for value in charge_values], charges),
            "Mass",
        )

    def _psm_numbers(self, batch: pa.RecordBatch, calculated_mz: np.ndarray) -> dict[str, np.ndarray]:
        """The float fields of a batch's PSMs, NaN for a missing value."""
        r = self._resolved
        mz = floats(batch, r.get("observed_mz", "m/z"))
        error_ppm = floats(batch, r.get("mass_error_ppm", "Mass error [ppm]"))
        # The mass error leaves the labels out, so it shifts the m/z of the peptidoform that carries them.
        observed_mz = np.where(np.isnan(calculated_mz), mz, calculated_mz) + mz * error_ppm * 1e-6
        with np.errstate(divide="ignore", invalid="ignore"):
            # Both m/z values must be positive for the error to be measurable.
            error = (observed_mz - calculated_mz) / calculated_mz * 1e6
        return {
            "calculated_mz": calculated_mz,
            "observed_mz": observed_mz,
            "mass_error_ppm": np.where((calculated_mz > 0) & (observed_mz > 0), error, np.nan),
            "rt": floats(batch, r.get("rt", "Retention time")) * _SECONDS_PER_MINUTE,
            "posterior_error_probability": floats(batch, r.get("posterior_error_probability", "PEP")),
            "ion_mobility": floats(batch, "1/K0"),
            "ccs": floats(batch, "CCS"),
        }

    def _psm_scores(self, batch: pa.RecordBatch, score_type: pa.DataType) -> pa.Array:
        """The Andromeda scores and precursor fraction of a batch's PSMs as ``additional_scores``; the names found are noted."""
        r = self._resolved
        score_columns = (r.get("andromeda_score", "Score"), r.get("andromeda_delta_score", "Delta score"), "PIF")
        scores = matrix([floats(batch, column) for column in score_columns], batch.num_rows)
        scored = ~np.isnan(scores)
        # MaxQuant writes 0 when it did not compute the fraction.
        scored[:, 2] &= scores[:, 2] != 0
        self._discovered_scores.update(name for name, seen in zip(_SCORE_NAMES, scored.any(axis=0)) if seen)
        return entry_lists(
            score_type,
            scored,
            {"score_name": np.array(_SCORE_NAMES, dtype=object), "score_value": scores, "higher_better": np.ones(3, dtype=bool)},
        )

    def _feature_ids(self, batch: pa.RecordBatch, id_type: pa.DataType) -> pa.Array:
        """The feature_id of each PSM's ``Evidence ID``, null without one."""
        feature_id = self._evidence_feature_ids.get
        evidence_ids = batch.column("Evidence ID").to_pandas()
        return pa.array([feature_id(int(value)) if pd.notna(value) else None for value in evidence_ids], type=id_type)

    def _psm_identity(self, row: dict) -> tuple | None:
        """Parse the peptide identity and its site localization."""
        r = self._resolved
        sequence = str(row.get(r.get("sequence", "Sequence"), ""))
        label, label_mods = self._psm_label(row)
        peptidoform = to_proforma(str(row.get(r.get("modified_sequence", "Modified sequence"), "")), self._fixed, label_mods)

        # Mirror the feature adapter: an empty/missing "Modified sequence"
        # yields no peptidoform, and the tuple-unpack must degrade to
        # (None, None) rather than a bare None (which raises TypeError and
        # aborts the whole PSM view).
        peptidoform, modifications = from_proforma(peptidoform, sequence) if peptidoform else (None, None)
        if peptidoform is None:
            # PsmSchema requires a peptidoform; a row with an empty/missing
            # "Modified sequence" is skipped rather than aborting the whole view.
            self.logger.debug("Skipping PSM row with empty modified sequence (sequence=%r)", sequence)
            return None
        sites = localization_sites(row, self._localization_columns, sequence)
        modifications, candidates = localize_modifications(modifications, sequence, sites)
        return sequence, peptidoform, modifications, candidates, label

    def _spectral_columns(self, batch: pa.RecordBatch, types: dict[str, pa.DataType]) -> dict[str, pa.Array]:
        """The peaks of each row, from ``Masses`` and ``Intensities``, with ion types and charges from ``Matches``."""
        values = [
            batch.column(name).to_pandas() if name in batch.schema.names else [None] * batch.num_rows for name in _PEAK_COLUMNS
        ]
        fields: dict[str, list] = {"mz_array": [], "intensity_array": [], "charge_array": [], "ion_type_array": []}
        for masses, intensities, matches in zip(*values):
            mz_array, intensity_array = self._spectral_arrays({"Masses": masses, "Intensities": intensities}, True)
            ion_types, charges = (
                peak_annotations(matches if pd.notna(matches) else None, len(mz_array)) if mz_array else (None, None)
            )
            for field, value in zip(fields, (mz_array, intensity_array, charges, ion_types)):
                fields[field].append(value)
        return {field: pa.array(entries, type=types[field]) for field, entries in fields.items()}

    @staticmethod
    def _spectral_arrays(row: dict, spectral_data: bool) -> tuple:
        """m/z and intensity arrays from the ``Masses``/``Intensities`` columns when ``spectral_data`` is set.

        An array that does not parse as numbers stays None.
        """
        mz_array = None
        intensity_array = None
        if spectral_data:
            masses_raw = row.get("Masses")
            if pd.notna(masses_raw) and masses_raw:
                try:
                    mz_array = [float(x) for x in str(masses_raw).split(";") if x.strip()]
                except ValueError:
                    pass

            intensities_raw = row.get("Intensities")
            if pd.notna(intensities_raw) and intensities_raw:
                try:
                    intensity_array = [float(x) for x in str(intensities_raw).split(";") if x.strip()]
                except ValueError:
                    pass
        return mz_array, intensity_array
