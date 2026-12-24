"""Shared base adapter for MaxQuant converters.

Provides common data-loading helpers used by
:class:`MaxQuantFeatureAdapter` and :class:`MaxQuantPgAdapter`.
"""

from __future__ import annotations

import re
from abc import ABC
from pathlib import Path
from typing import Iterable, Optional, Sequence

import duckdb
import numpy as np
import pyarrow as pa

from qpx.converters.base import BaseConverter
from qpx.converters.channel_labels import label_unimod, normalize_label, plex_for_columns, read_sdrf_labels
from qpx.converters.columnar import floats, joint_codes, value_codes
from qpx.converters.maxquant.constants import (
    PROTON_MASS,
    FixedMods,
    parameters_fixed_mods,
    sdrf_fixed_mods,
    summary_fixed_mods,
)
from qpx.converters.maxquant.protein_fields import parse_genes
from qpx.converters.ptm import compute_precursor_mz
from qpx.converters.utils import canonical_accession, mq_flag_to_bool, safe_float
from qpx.core.files import run_file_stem
from qpx.core.lazy_pandas import pd
from qpx.core.sql import literal_path, sql_build

# Reads evidence.txt or msms.txt ($1), whose run names are text even when all are numbers, as 10E1 and 11E1 are.
READ_RUN_TABLE = "read_csv_auto($1, delim='\t', header=true, auto_detect=true, null_padding=true, types={'Raw file': 'VARCHAR'})"
_REPORTER_COLUMN = re.compile(r"Reporter intensity (?:corrected )?(\d+)(?: .+)?")


class MaxQuantBaseAdapter(BaseConverter, ABC):
    """Base adapter with MaxQuant-specific loading utilities.

    Subclasses inherit ``load_sdrf()`` so the SDRF loading logic is
    defined once rather than duplicated across the feature and PG adapters.
    """

    # Fixed modifications written into peptidoforms; set by ``convert``.
    _fixed: FixedMods = ()
    # SILAC multiplet letter -> label, lightest first; set by ``convert``.
    _multiplet: dict[str, str] = {}
    # Canonical labels the SDRF assigns a sample, per run file stem; set by ``convert``.
    _run_labels: dict[str, set[str]] = {}

    def _sdrf_labels(self, run: str) -> set[str] | None:
        """The labels the SDRF gives a *Raw file*, which has no extension: that of ``X.raw.raw`` is ``X.raw``."""
        return self._run_labels.get(run) or self._run_labels.get(run_file_stem(run))

    @staticmethod
    def _norm_uniprot_id(pid: str) -> str:
        """Normalise a MaxQuant UniProt protein ID to its bare accession.

        Thin wrapper over :func:`qpx.converters.utils.canonical_accession`::

            sp|P55011|S12A2_HUMAN  →  P55011
            tr|A0A3B3IS91|..._HUMAN  →  A0A3B3IS91
            P55011  →  P55011  (returned as-is)
        """
        return canonical_accession(pid)

    def _experiment_runs(self, evidence: str, params: Sequence = ()) -> dict[str, list[str]]:
        """Map each MaxQuant *Experiment* to its member *Raw file* names, read from the relation *evidence*.

        proteinGroups.txt reports intensities per Experiment (e.g. ``Intensity
        <experiment>`` / ``Reporter intensity N <experiment>``), but a single
        Experiment can span several raw files (fractions, technical replicates).
        run.parquet, feature.parquet and psm.parquet are all keyed by the raw
        file name, so ``grouped_runs`` must expand each Experiment to its raw
        files to survive the sample join.

        Without an ``Experiment`` column, MaxQuant was set up without experiment
        names and all raw files are one experiment, keyed ``""``.

        Experiments and their raw files come in name order: ``DISTINCT`` returns
        them in an order that changes with DuckDB's threads, and the site rows
        of each site follow the experiments.

        Returns an empty dict when the evidence lacks the required columns, in
        which case callers try the SDRF mapping.
        """
        try:
            columns = self._conn.execute(sql_build("SELECT * FROM $evidence LIMIT 0", evidence=evidence), params).description
            experiment = '"Experiment"' if "Experiment" in {column[0] for column in columns} else "''"
            rows = self._conn.execute(
                sql_build(
                    'SELECT DISTINCT $experiment AS experiment, "Raw file" AS raw_file FROM $evidence '
                    'WHERE $experiment IS NOT NULL AND "Raw file" IS NOT NULL',
                    experiment=experiment,
                    evidence=evidence,
                ),
                params,
            ).fetchall()
        except duckdb.Error:
            self.logger.warning(
                "Could not read Experiment/Raw file from evidence.txt; trying the SDRF mapping",
                exc_info=True,
            )
            return {}

        mapping: dict[str, list[str]] = {}
        for experiment, raw_file in rows:
            exp = str(experiment)
            rf = str(raw_file)
            bucket = mapping.setdefault(exp, [])
            if rf not in bucket:
                bucket.append(rf)
        mapping = {experiment: sorted(mapping[experiment]) for experiment in sorted(mapping)}
        self.logger.info("Mapped %d MaxQuant experiment(s) to raw files", len(mapping))
        return mapping

    @staticmethod
    def _precursor_mz(
        batch: pa.RecordBatch, peptidoforms: tuple[list, np.ndarray], charges: tuple[list, np.ndarray], mass: str
    ) -> np.ndarray:
        """Theoretical m/z of each row, NaN for none, once per distinct peptidoform, charge and *mass* column value.

        *peptidoforms* and *charges* hold the distinct values and each row's index
        among them. A peptidoform of no known mass takes MaxQuant's mass.
        """
        (peptidoform_values, peptidoform_rows), (charge_values, charge_rows) = peptidoforms, charges
        precursors, first = joint_codes([value_codes(peptidoform_values)[peptidoform_rows], charge_rows], batch.num_rows)
        values = [
            compute_precursor_mz(peptidoform, charge) if peptidoform else None
            for peptidoform, charge in (
                (peptidoform_values[peptidoform_rows[row]], charge_values[charge_rows[row]]) for row in first
            )
        ]
        calculated = np.array(values, dtype=np.float64)[precursors]
        # MaxQuant's neutral mass, for a peptidoform of no known mass.
        neutral = floats(batch, mass)
        charge = np.array(charge_values, dtype=np.float64)[charge_rows]
        known = np.isnan(calculated) & ~np.isnan(neutral) & (neutral != 0) & (charge != 0)
        calculated[known] = (neutral[known] + charge[known] * PROTON_MASS) / charge[known]
        return calculated

    @staticmethod
    def _mz_fields(batch: pa.RecordBatch, resolved: dict[str, str], calculated_mz: np.ndarray) -> dict[str, np.ndarray]:
        """The m/z fields of a batch's features or PSMs, NaN for a missing value.

        MaxQuant's ``m/z`` is theoretical and leaves isobaric labels out. The
        recalibrated mass error is the measurement's deviation from it, labels
        included, so ``m/z`` shifted by the error is the measured m/z.
        """
        mz = floats(batch, resolved.get("observed_mz", "m/z"))
        observed_mz = mz + mz * floats(batch, resolved.get("mass_error_ppm", "Mass error [ppm]")) * 1e-6
        with np.errstate(divide="ignore", invalid="ignore"):
            # Both m/z values must be positive for the error to be measurable.
            error = (observed_mz - calculated_mz) / calculated_mz * 1e6
        return {
            "calculated_mz": calculated_mz,
            "observed_mz": observed_mz,
            "mass_error_ppm": np.where((calculated_mz > 0) & (observed_mz > 0), error, np.nan),
        }

    @classmethod
    def _protein_list(cls, cell) -> list[str]:
        """Normalised accessions of a ``;``-separated MaxQuant protein cell.

        This is the ``pg_accessions`` list the pg view writes for a
        ``proteinGroups.txt`` row, so the feature view reuses it to carry the
        same membership.
        """
        if cell is None or pd.isna(cell):
            return []
        return [cls._norm_uniprot_id(a.strip()) for a in str(cell).split(";") if a.strip()]

    @staticmethod
    def _targets(accessions: list[str]) -> list[str]:
        """*accessions* without the decoys (``REV__``) of one that maps to a target protein.

        MaxQuant puts a reversed protein holding a target peptide's sequence in the peptide's ``Proteins`` and in
        its target group, but it is no protein the peptide comes from.
        """
        return [accession for accession in accessions if not accession.startswith("REV__")] or accessions

    @classmethod
    def _group_members(cls, cell, reverse) -> list[str]:
        """The distinct members of a proteinGroups.txt group, a target group's without the decoys MaxQuant puts in it
        (:meth:`_targets`)."""
        accessions = list(dict.fromkeys(cls._protein_list(cell)))
        return accessions if mq_flag_to_bool(reverse) else cls._targets(accessions)

    @classmethod
    def _group_anchor(cls, majority_cell, accessions: list[str]) -> str:
        """The group's representative: the first ``Majority protein IDs`` entry among its members, else its first member."""
        return next((accession for accession in cls._protein_list(majority_cell) if accession in accessions), None) or (
            accessions[0] if accessions else ""
        )

    def _build_protein_group_maps(self, protein_groups_path: Optional[str]) -> dict:
        """Build protein-group lookup maps from proteinGroups.txt.

        Every map value is ``{"accessions", "anchor", "leader", "qvalue", "genes"}``,
        where ``accessions`` and ``anchor`` are exactly what the pg view writes
        for the group, and ``leader`` is MaxQuant's first ``Majority protein IDs``
        entry, which evidence.txt names as ``Leading razor protein``. Returns a dict with three sub-maps, and ``columns``,
        the proteinGroups.txt columns ``accessions`` and ``anchor`` come from:
            ``by_id``: proteinGroups ``id`` -> value. evidence.txt names each
                row's groups in ``Protein group IDs``, so this is the primary,
                exact key.
            ``by_group``: full protein-group membership (a ``frozenset`` of
                normalised accessions) -> value. Used, like ``by_accession``,
                only for rows without usable ``Protein group IDs``.
            ``by_accession``: single accession -> value, but *only* for
                accessions that belong to exactly one protein group.
                Ambiguous razor accessions (shared across groups) are excluded
                so a feature cannot inherit another group's q-value/genes via
                its leader.
        """
        empty = {"by_id": {}, "by_group": {}, "by_accession": {}, "columns": {}}
        if not protein_groups_path:
            return empty
        # On a connection of its own, as the maps may be built while the evidence loads into this one.
        with self._conn.cursor() as conn:
            df = conn.execute(
                "SELECT * FROM read_csv_auto($1, delim='\t', header=true, auto_detect=true, null_padding=true)",
                [literal_path(protein_groups_path)],
            ).df()
        self._require_protein_ids(df.columns, protein_groups_path)
        acc_col, qval_col, gene_col = self._detect_pg_columns(df)
        maps = self._build_pg_lookup(df, acc_col, qval_col, gene_col)
        anchor_col = "Majority protein IDs" if "Majority protein IDs" in df.columns else acc_col
        maps["columns"] = {"pg_accessions": acc_col, "anchor_protein": anchor_col}
        self.logger.info(
            "Built protein group maps: %d group(s), %d group id(s), %d unambiguous accession(s)",
            len(maps["by_group"]),
            len(maps["by_id"]),
            len(maps["by_accession"]),
        )
        return maps

    def _peptides_not_unique(self, peptides_path: Optional[str | Path], evidence_columns: set[str]) -> frozenset:
        """The ``id`` of every peptides.txt peptide whose ``Unique (Proteins)`` is ``no``; none without the file.

        evidence.txt names the peptide of each row by ``Peptide ID``, without which the file cannot apply.
        """
        if not peptides_path:
            return frozenset()
        if "Peptide ID" not in evidence_columns:
            raise ValueError(f"evidence.txt has no 'Peptide ID' column, which links its rows to {peptides_path}")
        with self._conn.cursor() as conn:
            rows = conn.execute(
                "SELECT id FROM read_csv($1, delim='\t', header=true, all_varchar=true) WHERE \"Unique (Proteins)\" = 'no'",
                [literal_path(peptides_path)],
            ).fetchall()
        return frozenset(int(peptide_id) for (peptide_id,) in rows)

    @staticmethod
    def _require_protein_ids(columns: Iterable[str], protein_groups_path: str) -> None:
        """proteinGroups.txt lists the members of each group in ``Protein IDs``; ``Majority protein IDs`` is a subset."""
        if "Protein IDs" not in columns:
            raise ValueError(f"{protein_groups_path} has no 'Protein IDs' column, which lists the members of each group")

    @staticmethod
    def _require_identity_columns(path: str, resolved: dict[str, str]) -> None:
        """Every row of evidence.txt and msms.txt names its run, peptidoform and charge."""
        fields = {"run_file_name": "Raw file", "modified_sequence": "Modified sequence", "charge": "Charge"}
        if missing := [f"'{column}'" for field, column in fields.items() if field not in resolved]:
            raise ValueError(
                f"{path} has no {' or '.join(missing)} column. MaxQuant 1.2, which writes 'Raw File', is not supported"
            )

    @staticmethod
    def _detect_pg_columns(df: pd.DataFrame) -> tuple:
        """Detect accession, q-value, and gene name columns in proteinGroups."""
        acc_col = "Protein IDs" if "Protein IDs" in df.columns else None
        qval_col = next((c for c in ["Q-value", "q-value", "Q.value"] if c in df.columns), None)
        gene_col = next((c for c in ["Gene names", "Gene Names"] if c in df.columns), None)
        return acc_col, qval_col, gene_col

    @staticmethod
    def _canonical_group_key(accessions) -> frozenset:
        """Order-independent key for a protein-group membership."""
        return frozenset(a.strip() for a in accessions if a and a.strip())

    def _build_pg_lookup(self, df: pd.DataFrame, acc_col: str, qval_col: Optional[str], gene_col: Optional[str]) -> dict:
        """Build the ``by_id``/``by_group``/``by_accession`` lookup maps (see caller)."""
        by_id: dict[int, dict] = {}
        by_group: dict[frozenset, dict] = {}
        acc_to_groups: dict[str, set] = {}
        acc_value: dict[str, dict] = {}

        def values(column: Optional[str]) -> list:
            return df[column].tolist() if column and column in df.columns else [None] * len(df)

        qval_vals = pd.to_numeric(df[qval_col], errors="coerce").tolist() if qval_col else [None] * len(df)
        columns = zip(
            values(acc_col),
            qval_vals,
            values(gene_col),
            values("Fasta headers"),
            values("Majority protein IDs"),
            values("id"),
            values("Reverse"),
        )
        for acc_raw, qval, gene_raw, fasta_raw, majority_raw, group_id, reverse in columns:
            accs = self._group_members(acc_raw, reverse)
            if not accs:
                continue
            value = {
                "accessions": accs,
                "anchor": self._group_anchor(majority_raw, accs),
                "leader": next(iter(self._protein_list(majority_raw)), None),
                "qvalue": safe_float(qval),
                "genes": parse_genes(gene_raw, fasta_raw),
            }
            if pd.notna(group_id):
                by_id[int(group_id)] = value
            key = self._canonical_group_key(accs)
            by_group.setdefault(key, value)
            # The leader too: evidence.txt names it as the leading protein even when it is no member (a REV__ decoy).
            for acc in {*value["accessions"], value["leader"]} - {None}:
                acc_to_groups.setdefault(acc, set()).add(key)
                acc_value.setdefault(acc, value)

        # Keep only accessions that map to a single protein group for the
        # leader fallback; ambiguous accessions would otherwise collide.
        by_accession = {acc: acc_value[acc] for acc, keys in acc_to_groups.items() if len(keys) == 1}
        return {"by_id": by_id, "by_group": by_group, "by_accession": by_accession}

    def _lookup_pg_entry(self, pg_maps: Optional[dict], pg_acc_list: list[str], anchor_protein: str) -> Optional[dict]:
        """The proteinGroups.txt group of a feature without ``Protein group IDs``, a ``by_id`` value, or None.

        Keyed on the full protein-group membership first; only falls back to the
        leader accession when that leader is unambiguous (belongs to one group).
        """
        if not pg_maps:
            return None
        entry = pg_maps.get("by_group", {}).get(self._canonical_group_key(pg_acc_list))
        if entry is None and anchor_protein:
            entry = pg_maps.get("by_accession", {}).get(anchor_protein)
        return entry

    def _fixed_mods(self, sdrf_path: Optional[str], source_path: str) -> FixedMods:
        """Fixed modifications as ``(accession, residues, terminus)``, as :func:`to_proforma` takes them.

        MaxQuant leaves fixed modifications and isobaric labels out of
        ``Modified sequence`` while ``Mass`` and ``m/z`` include the fixed ones.
        They are read from the SDRF ``MT=fixed`` entries, else from the
        ``parameters.txt`` or ``summary.txt`` MaxQuant writes next to
        *source_path*; an isobaric label none lists is added from the SDRF
        channel labels.
        """
        fixed: FixedMods = ()
        if sdrf_path:
            from qpx.core.sdrf import SDRFHandler

            fixed = sdrf_fixed_mods(SDRFHandler(sdrf_path).get_modification_parameters())
        folder = Path(source_path)
        fixed = (
            fixed
            or parameters_fixed_mods(folder.with_name("parameters.txt"))
            or summary_fixed_mods(folder.with_name("summary.txt"))
        )
        if not fixed:
            self.logger.warning(
                "Neither the SDRF nor MaxQuant's parameters.txt or summary.txt declares a fixed modification that can "
                "be placed, and MaxQuant leaves them out of 'Modified sequence', so peptidoforms carry none: the "
                "calculated_mz of a peptide with one lacks its mass, which is then part of mass_error_ppm"
            )
        label = label_unimod(read_sdrf_labels(sdrf_path))
        if label is not None and all(accession != f"UNIMOD:{label}" for accession, _, _ in fixed):
            fixed += ((f"UNIMOD:{label}", "", "N"), (f"UNIMOD:{label}", "K", ""))
        return fixed

    @staticmethod
    def load_sdrf(
        sdrf_path: Optional[str], columns: Iterable[str] = ()
    ) -> tuple[dict[str, set[str]], str, list[tuple[str, int]]]:
        """Load SDRF and return ``(run_labels, experiment_type, channels)``.

        When *sdrf_path* is ``None`` the method returns LFQ defaults.

        Args:
            sdrf_path: Filesystem path to the SDRF file, or ``None``.
            columns: Columns of the MaxQuant table; its reporter columns size the plex.

        Returns:
            A 3-tuple of:
              - *run_labels*: ``{run file stem -> canonical labels the SDRF assigns a sample}``
              - *experiment_type*: e.g. ``"LFQ"``, ``"TMT11"``
              - *channels*: ``(canonical label, 0-based reporter index)`` per declared
                isobaric channel, in plex order (empty for LFQ)
        """
        if not sdrf_path:
            return {}, "LFQ", []

        from qpx.core.sdrf import SDRFHandler

        handler = SDRFHandler(sdrf_path)
        experiment_type = handler.get_experiment_type_from_sdrf()
        table = handler.sdrf_table
        run_labels: dict[str, set[str]] = {}
        for data_file, label in zip(table["comment[data file]"], table["comment[label]"]):
            if pd.notna(data_file) and pd.notna(label):
                run_labels.setdefault(run_file_stem(str(data_file)), set()).add(normalize_label(str(label)))

        channels: list[tuple[str, int]] = []
        family = {"TMT": "TMT", "ITRAQ": "iTRAQ"}.get(re.sub(r"\d+", "", experiment_type))
        if family:
            labels = set().union(*run_labels.values())
            # MaxQuant numbers reporter columns by the plex order of the channels it was set up with,
            # N-isomer before C-isomer.
            n_columns = len({match.group(1) for column in columns if (match := _REPORTER_COLUMN.fullmatch(column))})
            index = {label: position - 1 for position, label in plex_for_columns(family, labels, n_columns).items()}
            channels = sorted(((label, index[label]) for label in labels), key=lambda channel: channel[1])
        return run_labels, experiment_type, channels
