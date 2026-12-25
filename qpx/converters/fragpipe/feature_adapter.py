"""FragPipe Feature adapter -- combined_ion.tsv to feature.parquet.

Loads a FragPipe ``combined_ion.tsv`` into DuckDB,
transforms feature rows into ``FeatureSchema``, and writes through ``FeatureWriter``.
"""

from __future__ import annotations

import logging
from typing import Callable, NamedTuple, Optional

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.base import BaseConverter, resolve_columns
from qpx.converters.columnar import (
    additional_lists,
    by_distinct,
    entry_lists,
    float_array,
    floats,
    matrix,
    named_entries,
    schema_table,
    single_entry_lists,
    taken,
)
from qpx.converters.fragpipe.constants import (
    DECOY_PREFIXES,
    is_decoy_accession,
    protein_accessions,
    to_modifications,
    to_proforma,
    unassigned_mass_shift,
    with_sequence_mods,
)
from qpx.converters.fragpipe.isobaric import MS1_INTENSITY, require_channel_columns
from qpx.converters.fragpipe.pg_adapter import require_label_free, resolve_experiment_runs
from qpx.converters.fragpipe.psm_adapter import parse_spectrum_id
from qpx.converters.mappings import get_field_mappings
from qpx.converters.ptm import compute_precursor_mz
from qpx.converters.utils import peptide_specificity, protein_groups_of
from qpx.core.lazy_pandas import pd
from qpx.core.sql import escape_path, sql_build
from qpx.writers.feature import FeatureWriter

logger = logging.getLogger(__name__)

_PSM_LOOKUP_SQL = """
            SELECT
                CAST("Spectrum" AS VARCHAR) AS spectrum,
                CAST("Peptide" AS VARCHAR) AS sequence,
                COALESCE(CAST("Assigned Modifications" AS VARCHAR), '') AS assigned_mods,
                CAST("Charge" AS INTEGER) AS charge,
                $obs_expr AS obs_mz,
                $calc_expr AS calc_mz,
                $pp_expr AS pp_prob,
                CAST("Protein" AS VARCHAR) AS protein,
                $im_expr AS ion_mobility,
                $mc_expr AS missed_cleavages,
                $mass_expr AS calculated_mass,
                $delta_expr AS delta_mass
            FROM _fp_psm_lookup"""

# Derive field map from central YAML mappings
_FEATURE_MAP = get_field_mappings("fragpipe", "feature")
# IonQuant's per-experiment ``Match Type`` column.
_IDENTIFICATION_TYPES = {"MS/MS": "direct", "MBR": "transferred"}
# The identification_type values, by code.
_TYPE_CODES = (None, "direct", "transferred")
_FEATURE_IDENTITY_COMPOSITE = (
    "quantification_unit_id",
    "peptidoform",
    "charge",
    "compensation_voltage",
)


def _mapped_proteins(protein: object, mapped: object) -> list[str]:
    """Every protein a peptide maps to: its ``Protein`` and ``Mapped Proteins``, without the decoys of a target peptide.

    A decoy protein holding a target peptide's sequence is not a protein it comes from.
    """
    accessions = protein_accessions(protein, mapped)
    if is_decoy_accession(protein):
        return accessions
    return [accession for accession in accessions if not accession.startswith(DECOY_PREFIXES)]


class _PsmInfo(NamedTuple):
    """Fields a feature takes from its best PSM; tuples keep a million-PSM lookup small."""

    observed_mz: float | None
    calculated_mz: float | None
    pep: float | None
    is_decoy: bool
    scan: int
    ion_mobility: float | None
    missed_cleavages: int | None


class _PsmTable(NamedTuple):
    """The PSMs of a lookup as arrays, after which a last, null entry stands for none.

    *entries* gives the entry of each ``(peptidoform, charge)`` per source file; *fields*
    the feature fields each entry gives, calculated_mz null where it does not give one.
    """

    entries: dict[tuple[str, str], dict[str, int]]
    fields: dict[str, pa.Array]
    scans: np.ndarray


def _psm_table(lookup: dict[tuple, _PsmInfo]) -> _PsmTable:
    """The PSMs of a ``(source_file, peptidoform, charge)`` lookup as a :class:`_PsmTable`."""
    entries: dict[tuple[str, str], dict[str, int]] = {}
    for entry, (source, peptidoform, charge) in enumerate(lookup):
        entries.setdefault((peptidoform, charge), {})[source] = entry
    psms = [*lookup.values(), _PsmInfo(None, None, None, None, 0, None, None)]
    fields = {
        "posterior_error_probability": pa.array([psm.pep for psm in psms], pa.float64()),
        "is_decoy": pa.array([psm.is_decoy for psm in psms], pa.bool_()),
        "calculated_mz": pa.array([psm.calculated_mz or None for psm in psms], pa.float64()),
        "observed_mz": pa.array([psm.observed_mz for psm in psms], pa.float64()),
        "mass_error_ppm": pa.array([_mass_error_ppm(psm) for psm in psms], pa.float64()),
        "ion_mobility": pa.array([psm.ion_mobility for psm in psms], pa.float64()),
        "missed_cleavages": pa.array([psm.missed_cleavages for psm in psms], pa.int64()),
    }
    return _PsmTable(entries, fields, np.array([psm.scan for psm in psms], dtype=np.int64))


def _mass_error_ppm(psm: _PsmInfo) -> float | None:
    """The PSM's mass error, from its observed and calculated m/z."""
    calculated, observed = psm.calculated_mz, psm.observed_mz
    return 1e6 * (observed - calculated) / calculated if calculated and observed else None


def _match_types(batch: pa.RecordBatch, experiments: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Per row and experiment, whether match-between-runs transferred the ion there, and its identification_type code."""
    transferred = np.zeros((batch.num_rows, len(experiments)), dtype=bool)
    codes = np.zeros((batch.num_rows, len(experiments)), dtype=np.int64)
    for position, experiment in enumerate(experiments):
        column = f"{experiment} Match Type"
        inverse, values = by_distinct(batch, [column], lambda row, column=column: row.get(column))
        transferred[:, position] = np.array([value == "MBR" for value in values], dtype=bool)[inverse]
        codes[:, position] = np.array([_TYPE_CODES.index(_IDENTIFICATION_TYPES.get(value)) for value in values])[inverse]
    return transferred, codes


def _identity_columns(groups: list[tuple[np.ndarray, list]], rows: np.ndarray, types: dict) -> tuple[dict, pa.Array]:
    """The peptide, protein, gene and charge columns of the features at *rows*, and each one's is_decoy from its proteins."""
    (peptides, peptide_values), (proteins, protein_values), (genes, gene_values), (charges, charge_values) = groups
    columns = {
        "gg_names": taken([value[0] for value in gene_values], genes[rows], types["gg_names"]),
        "charge": taken(charge_values, charges[rows], types["charge"]),
    }
    for position, field in enumerate(("sequence", "peptidoform", "modifications")):
        columns[field] = taken([value[position] for value in peptide_values], peptides[rows], types[field])
    for position, field in enumerate(("pg_accessions", "anchor_protein", "unique", "is_group_unique")):
        columns[field] = taken([value[position] for value in protein_values], proteins[rows], types[field])
    return columns, taken([value[4] for value in protein_values], proteins[rows], pa.bool_())


def _run_columns(
    experiment_runs: dict[str, list[str]], positions: np.ndarray, transferred: np.ndarray, type_codes: np.ndarray, types: dict
) -> dict[str, pa.Array]:
    """The run columns of features in the experiments at *positions*, transferred there or not, of *type_codes*."""
    experiments = list(experiment_runs)
    single = [runs[0] if len(runs) == 1 else None for runs in experiment_runs.values()]
    at = pa.array(positions)
    return {
        "run_file_name": pa.array([runs[0] for runs in experiment_runs.values()], types["run_file_name"]).take(at),
        "quantification_unit_id": pa.array(experiments, types["quantification_unit_id"]).take(at),
        "id_run_file_name": pa.array([*single, None], types["id_run_file_name"]).take(
            pa.array(np.where(transferred, len(experiments), positions))
        ),
        "identification_type": pa.array(_TYPE_CODES, types["identification_type"]).take(pa.array(type_codes)),
    }


def _psm_rank(pep: float | None, scan: int) -> tuple[float, int]:
    """Order PSMs best first: lowest PEP (a missing one last), then lowest scan."""
    return (pep if pep is not None else float("inf"), scan)


def _pg_proteins(accessions: list[str]) -> list[dict] | None:
    """pg_protein structs of *accessions*; FragPipe gives no positions, so those are null."""
    return [{"accession": acc, "start": None, "end": None, "pre": None, "post": None} for acc in accessions] or None


class FragPipeFeatureAdapter(BaseConverter):
    """Convert FragPipe ``combined_ion.tsv`` to ``feature.parquet``.

    Usage::

        with FragPipeFeatureAdapter() as adapter:
            adapter.convert(
                feature_path="combined_ion.tsv",
                output_path="feature.parquet",
            )
    """

    # Members of each protein group by lead accession, from combined_protein.tsv.
    _protein_groups: dict[str, list[str]] = {}
    _groups_of: dict[str, set[frozenset[str]]] = {}
    # Sequence and every mapped protein of each converted peptidoform.
    _pepmap: dict[str, tuple[str, list[str]]] = {}
    # Channel column -> label of a one-plex ion.tsv; empty for label-free input.
    _channels: dict[str, str] = {}

    def load_channels(self, channels: dict[str, str]) -> None:
        """Read reporter-ion quantities from these columns of a one-plex ion.tsv."""
        self._channels = channels

    def load_protein_groups(self, protein_path: str) -> None:
        """Read the members of each protein group from FragPipe ``combined_protein.tsv``.

        An ion names its group by the lead ``Protein``; the group also holds the
        lead's ``Indistinguishable Proteins``. Features then carry the full
        membership that the pg view writes, so the two join; without this call a
        feature lists only its lead protein. Without ``Indistinguishable Proteins`` the
        groups are unknown, so the file must have it.
        """
        columns = ["Protein", "Indistinguishable Proteins"]
        proteins = pd.read_csv(protein_path, sep="\t", dtype=str, usecols=columns)[columns]
        groups = (protein_accessions(lead, others) for lead, others in proteins.itertuples(index=False))
        self._protein_groups = {members[0]: members for members in groups if members}
        self._groups_of = protein_groups_of(self._protein_groups.values())

    def convert(
        self,
        feature_path: str,
        output_path: str,
        sdrf_path: Optional[str] = None,
        psm_path: Optional[str] = None,
        experiment_to_runs: dict[str, list[str]] | None = None,
        experiment_annotation_path: Optional[str] = None,
        chunksize: int = 500_000,
        creator: str = "fragpipe",
    ) -> None:
        """Run the combined_ion.tsv -> feature.parquet conversion.

        Args:
            feature_path: Path to FragPipe ``combined_ion.tsv``.
            output_path: Destination Parquet path.
            sdrf_path: Optional SDRF fallback for mapping experiments to raw runs; without any
                mapping an experiment is its own run, and one a mapping leaves out raises ``ValueError``.
            psm_path: Optional path to FragPipe ``psm.tsv`` for PSM-level lookups
                (mass error, PEP, scan, is_decoy).
            experiment_to_runs: Optional explicit mapping from each experiment
                intensity prefix to its member raw runs.
            experiment_annotation_path: Optional FragPipe
                ``experiment_annotation.tsv`` providing that mapping.
            chunksize: Records per batch; a row gives one record per
                experiment, so ``chunksize // experiments`` rows are read at a time.
            creator: Creator tag in Parquet metadata.
        """
        if not self._channels:
            require_label_free(sdrf_path)

        # Step 1: Load feature file into DuckDB
        self._load_feature_file(feature_path)

        # Step 2: Resolve column mappings against actual input columns
        actual_cols = {
            c[0]
            for c in self._conn.execute(
                "SELECT column_name FROM information_schema.columns WHERE table_name='fragpipe_features'"
            ).fetchall()
        }
        self._resolved = resolve_columns(_FEATURE_MAP, actual_cols)

        # Step 3: Detect format and experiment columns, and resolve each
        # experiment to its raw runs
        self._require_ion_format()
        if self._channels:
            require_channel_columns(self._channels, actual_cols, feature_path)
        experiments = list(experiment_to_runs) if self._channels else self._detect_experiment_columns()
        self.logger.info("Detected ion format, experiments: %s", experiments)
        experiment_runs = resolve_experiment_runs(experiments, experiment_to_runs, experiment_annotation_path, sdrf_path)

        # Step 4: Build PSM lookup if psm.tsv provided
        psm_lookup = self._build_psm_lookup(psm_path) if psm_path else {}
        multi_run = [experiment for experiment, runs in experiment_runs.items() if len(runs) > 1]
        if psm_lookup and multi_run:
            self.logger.warning("Skipping PSM enrichment for multi-run FragPipe experiment(s): %s", ", ".join(multi_run))
        psms = _psm_table(psm_lookup)
        self._pepmap = {}

        # Step 5: Stream and transform
        with FeatureWriter(
            output_path,
            creator=creator,
            identity_composite=_FEATURE_IDENTITY_COMPOSITE,
            struct_tables="fragpipe",
        ) as writer:
            schema = writer.record_schema
            for batch in self._query_batched("SELECT * FROM fragpipe_features", max(1, chunksize // len(experiments))):
                table = self._feature_table(batch, schema, experiment_runs, psms)
                if table is not None:
                    writer.write_record_table(table)

        self.logger.info(f"FragPipe feature conversion complete -> {output_path}")

    # ------------------------------------------------------------------
    # Data loading
    # ------------------------------------------------------------------

    def _load_feature_file(self, path: str) -> None:
        """Load combined_ion.tsv into DuckDB."""
        # Ions are loaded, and written, in the order of the file's lines.
        self._conn.execute("SET preserve_insertion_order=true")
        self._conn.execute(
            sql_build(
                """CREATE TABLE fragpipe_features AS
            SELECT * FROM read_csv_auto('$path',
                delim='\t', header=true, auto_detect=true)""",
                path=escape_path(path),
            )
        )
        count = self._conn.execute("SELECT COUNT(*) FROM fragpipe_features").fetchall()[0][0]
        self.logger.info(f"Loaded {count:,} FragPipe feature rows")

    def _require_ion_format(self) -> None:
        """Reject peptide-level input whose quantities cannot be split by charge."""
        cols = self._conn.execute(
            "SELECT column_name FROM information_schema.columns WHERE table_name='fragpipe_features'"
        ).fetchall()
        col_names = {c[0] for c in cols}
        if "Charge" in col_names:
            return
        if "Charges" in col_names:
            raise ValueError(
                "FragPipe combined_peptide.tsv is peptide-level: its intensity cannot be assigned to individual "
                "charges without duplicating quantity. Use combined_ion.tsv for Feature conversion."
            )
        raise ValueError("FragPipe Feature input must be combined_ion.tsv with a Charge column")

    def _detect_experiment_columns(self) -> list[str]:
        """Detect per-experiment intensity columns.

        FragPipe feature files have columns like ``<experiment> Intensity``.
        ``<experiment> MaxLFQ Intensity`` is a derived value for the same
        experiment, not a separate experiment.
        """
        cols = self._conn.execute(
            "SELECT column_name FROM information_schema.columns WHERE table_name='fragpipe_features'"
        ).fetchall()
        col_names = [c[0] for c in cols]

        experiments = set()
        for col in col_names:
            if col.endswith(" Intensity") and not col.endswith(" MaxLFQ Intensity"):
                experiments.add(col[: -len(" Intensity")])
        if not experiments:
            raise ValueError(
                "FragPipe combined_ion.tsv has no '<experiment> Intensity' columns; a one-plex ion.tsv holds "
                "its reporter quantities in channel columns, which --annotation-file names"
            )
        return sorted(experiments)

    # ------------------------------------------------------------------
    # PSM lookup
    # ------------------------------------------------------------------

    def _build_psm_lookup(self, psm_path: str) -> dict[tuple, _PsmInfo]:
        """Build a lookup for feature-level PSM enrichment.

        Streams the needed columns of FragPipe ``psm.tsv`` and keeps the best PSM
        (lowest PEP, then lowest scan) providing mass error, PEP, scan, and
        decoy flag, whatever order DuckDB returns the rows in.

        Each PSM is registered under its exact
        ``(source_file, peptidoform, charge)`` key. The experiment-to-source
        mapping is resolved separately from FragPipe metadata; no run-agnostic
        precursor fallback is used because it can attach one run's PSM to every
        experiment in a combined results table.
        """
        lookup: dict[tuple, _PsmInfo] = {}

        self._conn.execute(
            sql_build(
                """CREATE TEMPORARY VIEW _fp_psm_lookup AS
            SELECT * FROM read_csv_auto('$path',
                delim='\t', header=true, auto_detect=true)""",
                path=escape_path(psm_path),
            )
        )

        # Detect columns
        actual_cols = {
            c[0]
            for c in self._conn.execute(
                "SELECT column_name FROM information_schema.columns WHERE table_name='_fp_psm_lookup'"
            ).fetchall()
        }

        result = self._conn.execute(self._psm_lookup_query(actual_cols))
        count = 0
        while rows := result.fetchmany(100_000):
            count += len(rows)
            for values in rows:
                self._add_psm_lookup_row(lookup, values)

        self._conn.execute("DROP VIEW IF EXISTS _fp_psm_lookup")
        self.logger.info(
            "PSM lookup: %s unique keys from %s PSM rows of %s", format(len(lookup), ","), format(count, ","), psm_path
        )

        return lookup

    # ------------------------------------------------------------------
    # Transform
    # ------------------------------------------------------------------

    def _feature_table(
        self, batch: pa.RecordBatch, schema: pa.Schema, experiment_runs: dict[str, list[str]], psms: _PsmTable
    ) -> Optional[pa.Table]:
        """The features of *batch* on *schema*: one per row and experiment with intensity, in row order.

        A feature is keyed by the experiment's first raw run, a member of its pg
        ``grouped_runs``; the experiment stays the ``quantification_unit_id``.
        """
        r = self._resolved
        found = self._kept_rows(batch, self._row_groups(), "FragPipe feature")
        if found is None:
            return None
        batch, groups = found
        (peptides, peptide_values), (proteins, protein_values), _, (charges, charge_values) = groups
        experiments = list(experiment_runs)
        values, quantified = self._quantities(batch, experiments)
        rows, positions = np.nonzero(quantified)
        if not rows.size:
            return None
        self._note_peptides(np.unique(rows), peptides, peptide_values, proteins, protein_values)
        transferred, type_codes = _match_types(batch, experiments)
        keys = [(peptide_values[p][1], str(charge_values[c])) for p, c in zip(peptides, charges)] if psms.entries else []
        entries = pa.array(self._psm_entries(psms, experiment_runs, keys, transferred)[rows, positions])
        types = {field.name: field.type for field in schema}
        columns, decoy = _identity_columns(groups, rows, types)
        columns |= {name: array.take(entries).cast(types[name]) for name, array in psms.fields.items()}
        mz = float_array(floats(batch, r.get("calculated_mz", "M/Z")), pa.float64()).take(pa.array(rows))
        columns["calculated_mz"] = pc.coalesce(columns["calculated_mz"], mz.cast(types["calculated_mz"]))
        columns["is_decoy"] = pc.coalesce(columns["is_decoy"], decoy)
        compensation_voltage = floats(batch, r.get("compensation_voltage", "Compensation Voltage"))[rows]
        voltage = np.where(np.isnan(compensation_voltage) | (compensation_voltage == 0), 0.0, compensation_voltage)
        scans = psms.scans[entries.to_numpy()]
        columns |= {
            "compensation_voltage": pa.array(voltage).cast(types["compensation_voltage"]),
            "scan": pa.ListArray.from_arrays(
                pa.array(np.concatenate([[0], np.cumsum(scans > 0)]), pa.int32()),
                pa.array(scans[scans > 0]).cast(types["scan"].value_type),
                type=types["scan"],
            ),
            **_run_columns(experiment_runs, positions, transferred[rows, positions], type_codes[rows, positions], types),
            **self._intensities(batch, values, rows, positions, types),
        }
        return schema_table(columns, schema, len(rows))

    def _row_groups(self) -> list[tuple[list[str], Callable[[dict], object]]]:
        """The groups of _kept_rows: the columns of an ion's peptide, proteins, gene and charge."""
        r = self._resolved
        peptide = [
            r.get("sequence", "Peptide Sequence"),
            r.get("modifications", "Assigned Modifications"),
            r.get("modified_sequence", "Modified Sequence"),
        ]
        return [
            (peptide, self._peptide),
            ([r.get("pg_accessions", "Protein"), "Mapped Proteins"], self._proteins),
            ([r.get("gg_names", "Gene")], self._genes),
            ([r.get("charge", "Charge")], self._charge),
        ]

    def _peptide(self, row: dict) -> tuple:
        """Sequence, peptidoform and modifications of an ion.

        The peptidoform is ProForma of the sequence and Assigned Modifications,
        adding those only Modified Sequence gives.
        """
        r = self._resolved
        sequence = str(row.get(r.get("sequence", "Peptide Sequence"), ""))
        assigned_mods_raw = row.get(r.get("modifications", "Assigned Modifications"), "")
        assigned_mods = str(assigned_mods_raw) if pd.notna(assigned_mods_raw) and assigned_mods_raw else ""
        modified_sequence = row.get(r.get("modified_sequence", "Modified Sequence"))
        if isinstance(modified_sequence, str):
            assigned_mods = with_sequence_mods(assigned_mods, modified_sequence)
        peptidoform = to_proforma(assigned_mods, sequence)
        return sequence, peptidoform, to_modifications(assigned_mods, sequence)[1] if assigned_mods else None

    def _proteins(self, row: dict) -> tuple:
        """pg_accessions, anchor_protein, unique, is_group_unique and is_decoy of an ion's Protein, and every protein it maps to.

        The group is the lead protein's group members; with every protein the peptide
        maps to (null without Mapped Proteins), they decide uniqueness. Without a PSM,
        is_decoy falls back to the decoy prefix on the raw protein field, before parsing
        strips e.g. the ``rev_`` prefix.
        """
        protein_raw = row.get(self._resolved.get("pg_accessions", "Protein"))
        leads = protein_accessions(protein_raw)
        anchor_protein = leads[0] if leads else ""
        members = self._protein_groups.get(anchor_protein) or leads
        mapped = _mapped_proteins(protein_raw, row["Mapped Proteins"]) if "Mapped Proteins" in row else None
        unique, specific = peptide_specificity(mapped, members, self._groups_of)
        return _pg_proteins(members), anchor_protein, unique, specific, is_decoy_accession(protein_raw), mapped

    def _genes(self, row: dict) -> tuple:
        """The gg_names of an ion, in a tuple."""
        gene_raw = row.get(self._resolved.get("gg_names", "Gene"), "")
        return ([str(gene_raw)] if pd.notna(gene_raw) and gene_raw else None,)

    def _charge(self, row: dict) -> int:
        """The charge of an ion."""
        return int(row.get(self._resolved.get("charge", "Charge"), 0))

    def _quantities(self, batch: pa.RecordBatch, experiments: list[str]) -> tuple[np.ndarray, np.ndarray]:
        """The intensity of each row per experiment, or per channel of a one-plex ion.tsv, and whether it is quantified in each experiment.

        An ion is quantified in a channel, and so in every experiment, when it has
        intensity in any channel.
        """
        if self._channels:
            values = matrix([floats(batch, column) for column in self._channels], batch.num_rows)
            return values, np.repeat((values > 0).any(axis=1)[:, None], len(experiments), axis=1)
        values = matrix([floats(batch, f"{experiment} Intensity") for experiment in experiments], batch.num_rows)
        return values, values > 0

    def _intensities(
        self, batch: pa.RecordBatch, values: np.ndarray, rows: np.ndarray, positions: np.ndarray, types: dict
    ) -> dict[str, pa.Array]:
        """intensities and additional_intensities of the features of each (row, experiment) pair.

        A label-free feature has its experiment's intensity; a one-plex one every channel,
        null for FragPipe's zero, with the MS1 intensity beside them.
        """
        kind = types["intensities"]
        if not self._channels:
            return {"intensities": single_entry_lists(kind, pa.repeat("LFQ", len(rows)), values[rows, positions])}
        labels = np.array(list(self._channels.values()), dtype=object)
        present = values > 0
        intensities = entry_lists(
            kind, np.ones(values.shape, dtype=bool), {"label": labels, "intensity": np.where(present, values, np.nan)}
        )
        ms1 = floats(batch, "Intensity")
        # The precursor's MS1 intensity, once per feature under its first quantified channel.
        additional = additional_lists(
            types["additional_intensities"],
            pa.array(labels[present.argmax(axis=1)], pa.string()),
            named_entries(types["additional_intensities"], MS1_INTENSITY, ms1, ms1 > 0),
        )
        at_rows = pa.array(rows)
        return {"intensities": intensities.take(at_rows), "additional_intensities": additional.take(at_rows)}

    @staticmethod
    def _psm_entries(
        psms: _PsmTable, experiment_runs: dict[str, list[str]], keys: list[tuple[str, str]], transferred: np.ndarray
    ) -> np.ndarray:
        """The PSM entry of each row per experiment, the last, null one where it has none.

        The identifying run, and so its PSM, is known only for a one-run experiment
        whose feature was identified there by MS/MS rather than transferred by
        match-between-runs. One combined feature of a multi-run experiment cannot
        represent one fraction's PSM.
        """
        none = len(psms.scans) - 1
        found = np.full(transferred.shape, none, dtype=np.int64)
        experiments_of_run: dict[str, list[int]] = {}
        for position, runs in enumerate(experiment_runs.values()):
            if len(runs) == 1:
                experiments_of_run.setdefault(runs[0], []).append(position)
        for row, key in enumerate(keys):
            for source, entry in psms.entries.get(key, {}).items():
                found[row, experiments_of_run.get(source, [])] = entry
        found[transferred] = none
        return found

    def _note_peptides(
        self, rows: np.ndarray, peptides: np.ndarray, peptide_values: list, proteins: np.ndarray, protein_values: list
    ) -> None:
        """Track the scores of the modifications of the ions in *rows*, and add each one's mapped proteins to the pepmap."""
        self._track_scores([{"modifications": peptide_values[peptide][2]} for peptide in np.unique(peptides[rows])])
        for row in rows:
            mapped = protein_values[proteins[row]][5]
            if mapped is not None:
                sequence, peptidoform, _ = peptide_values[peptides[row]]
                self._pepmap.setdefault(peptidoform, (sequence, mapped))

    def write_pepmap(self, output_path: str, creator: str = "fragpipe") -> bool:
        """Write every protein each converted peptidoform maps to as the pepmap view.

        ``pg_accessions`` of the feature view holds the peptide's protein group;
        ``Protein`` and ``Mapped Proteins`` of combined_ion list every protein the
        peptide maps to. Returns whether a file was written: not for an ion table
        without ``Mapped Proteins`` or without features.
        """
        return self._write_pepmap(output_path, self._pepmap, creator)

    @staticmethod
    def _psm_lookup_query(actual_cols: set[str]) -> str:
        """Build the typed PSM enrichment query."""
        # Observed m/z: prefer calibrated
        obs_col = "Calibrated Observed M/Z" if "Calibrated Observed M/Z" in actual_cols else "Observed M/Z"
        calc_col = "Calculated M/Z"
        has_obs = obs_col in actual_cols
        has_calc = calc_col in actual_cols

        obs_expr = f'TRY_CAST("{obs_col}" AS DOUBLE)' if has_obs else "NULL"
        calc_expr = f'TRY_CAST("{calc_col}" AS DOUBLE)' if has_calc else "NULL"

        # PeptideProphet probability ("Probability" in FragPipe 22) → PEP = 1 - prob
        pp_col = next((col for col in ("PeptideProphet Probability", "Probability") if col in actual_cols), None)
        pp_expr = f'TRY_CAST("{pp_col}" AS DOUBLE)' if pp_col else "NULL"

        # Ion mobility
        has_im = "Ion Mobility" in actual_cols
        im_expr = 'TRY_CAST("Ion Mobility" AS DOUBLE)' if has_im else "NULL"

        # Missed cleavages
        has_mc = "Number of Missed Cleavages" in actual_cols
        mc_expr = 'TRY_CAST("Number of Missed Cleavages" AS INTEGER)' if has_mc else "NULL"

        # Mass shift of an open or mass-offset search
        has_shift = {"Calculated Peptide Mass", "Delta Mass"} <= actual_cols
        mass_expr = 'TRY_CAST("Calculated Peptide Mass" AS DOUBLE)' if has_shift else "NULL"
        delta_expr = 'TRY_CAST("Delta Mass" AS DOUBLE)' if has_shift else "NULL"

        sql = sql_build(
            _PSM_LOOKUP_SQL,
            obs_expr=obs_expr,
            calc_expr=calc_expr,
            pp_expr=pp_expr,
            im_expr=im_expr,
            mc_expr=mc_expr,
            mass_expr=mass_expr,
            delta_expr=delta_expr,
        )
        return sql

    def _add_psm_lookup_row(self, lookup: dict, values: tuple) -> None:
        """Register the PSM for an exact source and precursor key if it beats the one there."""
        (
            spectrum,
            sequence,
            assigned_mods,
            charge,
            obs_mz,
            calc_mz,
            pp_prob,
            protein,
            ion_mobility,
            missed_cleavages_val,
            calculated_mass,
            delta_mass,
        ) = values
        source_file, scan_number = parse_spectrum_id(spectrum)

        sequence = str(sequence) if sequence else ""
        assigned_mods = str(assigned_mods) if assigned_mods else ""
        # A PSM with an unassigned mass shift is another molecule than the ion.
        if unassigned_mass_shift(assigned_mods, sequence, calculated_mass, delta_mass) is not None:
            return
        peptidoform = to_proforma(assigned_mods, sequence)
        charge_str = str(charge) if charge is not None else "0"

        key = (source_file, peptidoform, charge_str)
        # PEP = 1 - PeptideProphet Probability
        pep = None
        if pp_prob is not None:
            pep = 1.0 - pp_prob if pp_prob <= 1.0 else pp_prob
        current = lookup.get(key)
        if current is None or _psm_rank(pep, scan_number) < _psm_rank(current.pep, current.scan):
            lookup[key] = _PsmInfo(
                observed_mz=float(obs_mz) if obs_mz is not None else None,
                calculated_mz=compute_precursor_mz(peptidoform, int(charge_str))
                or (float(calc_mz) if calc_mz is not None else None),
                pep=pep,
                is_decoy=is_decoy_accession(protein),
                scan=scan_number,
                ion_mobility=float(ion_mobility) if ion_mobility is not None else None,
                missed_cleavages=int(missed_cleavages_val) if missed_cleavages_val is not None else None,
            )
