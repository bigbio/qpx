"""Proteome Discoverer ``PSMs.txt`` to the feature view: the spectra of one precursor in one run."""

from __future__ import annotations

import re
from typing import Optional

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.channel_labels import normalize_label
from qpx.converters.columnar import (
    BatchColumns,
    additional_lists,
    entry_lists,
    floats,
    matrix,
    named_entries,
    single_entry_lists,
    taken,
)
from qpx.converters.proteome_discoverer.reports import PdPsmTable, peptide_identity, score_entries, split_accessions
from qpx.converters.ptm import compute_precursor_mz
from qpx.converters.utils import peptide_specificity, protein_groups_of
from qpx.core.lazy_pandas import pd
from qpx.core.sql import sql_build
from qpx.writers.feature import FeatureWriter

_REPORTER_COLUMN = re.compile(r"^Abundance:? (\d{3}[NCD]?)$")
_ABUNDANCE_COLUMN = re.compile(r"^Abundance:? ")
# The candidates of one spectrum carry its reporter values, so a spectrum counts once,
# for the precursor of its first candidate. A label-free abundance is the precursor's, so
# there the precursors of a chimeric spectrum, at different m/z, count apart. A window holds
# the rows it orders, so the windows take the columns they need and the PSMs they keep are
# joined back; as a window returns its rows in no fixed order, features are written at the
# export row of their PSM.
_FEATURE_SQL = """SELECT * FROM pd_psms JOIN (
    SELECT _row, $aggregates
    FROM (SELECT * FROM pd_psms WHERE $used QUALIFY row_number() OVER (PARTITION BY $spectrum ORDER BY $candidate) = 1)
    WINDOW g AS (PARTITION BY _run, _sequence, _modifications, _charge)
    QUALIFY row_number() OVER (g ORDER BY _qvalue NULLS LAST, _scan, _row) = 1
) USING (_row)
ORDER BY _row"""


def _joined(lists: pa.Array) -> pa.Array:
    """The cells of each list joined by ``;``, a missing cell as an empty one; null for a missing list."""
    cells = pa.ListArray.from_arrays(lists.offsets, pc.fill_null(lists.values, ""), mask=lists.is_null())
    return pc.binary_join(cells, ";")


def reporter_channels(columns) -> dict[str, str]:
    """Reporter abundance column of a PSM export -> canonical label of its channel."""
    return {column: normalize_label(match.group(1)) for column in columns if (match := _REPORTER_COLUMN.match(column))}


class ProteomeDiscovererFeatureAdapter(PdPsmTable):
    """Sum the reporter abundances of a precursor's spectra, or take their largest MS1 abundance."""

    _pepmap: dict[str, tuple[str, set[str]]] = {}
    _protein_groups: dict[str, list[str]] = {}
    _groups_of: dict[str, set[frozenset[str]]] = {}
    _genes: dict[str, str] = {}
    _channels: dict[str, str] = {}

    def load_protein_groups(self, groups: dict[str, list[str]], genes: dict[str, str]) -> None:
        """The members and gene of each master protein, from the Proteins export."""
        self._protein_groups, self._genes = groups, genes
        self._groups_of = protein_groups_of(groups.values())

    def convert(self, output_path: str, *, chunksize: int = 20_000) -> bool:
        """Write the features; returns whether the export held any quantity."""
        self._pepmap = {}
        self._channels = self._reporter_columns()
        ms1 = self._resolved.get("ms1_abundance")
        if not self._channels and ms1 is None:
            self.logger.warning("This PSM export has no abundance columns, so no feature view is written")
            return False
        with FeatureWriter(output_path, creator="proteome_discoverer", struct_tables="proteome_discoverer") as writer:
            schema = writer.record_schema
            for batch in self._query_batched(self._query(ms1), chunksize):
                table = self._feature_table(batch, schema)
                if table is not None:
                    writer.write_record_table(table)
        return True

    def write_pepmap(self, output_path: str) -> bool:
        """Write the proteins of each converted peptidoform, over all its precursors."""
        pepmap = {peptidoform: (sequence, sorted(proteins)) for peptidoform, (sequence, proteins) in self._pepmap.items()}
        return self._write_pepmap(output_path, pepmap, "proteome_discoverer")

    def _reporter_columns(self) -> dict[str, str]:
        """Reporter column -> canonical label; other abundance columns (SILAC) stop the conversion."""
        columns = sorted(self.get_table_columns("pd_psms"))
        channels = reporter_channels(columns)
        other = [column for column in columns if _ABUNDANCE_COLUMN.match(column) and column not in channels]
        if other:
            raise ValueError(f"Proteome Discoverer MS1-label abundance columns are not converted: {', '.join(other)}")
        return channels

    def _query(self, ms1: str | None) -> str:
        """One row per run, sequence, modifications and charge, over the spectra PD used to quantify.

        Each spectrum counts once, or each precursor m/z of a spectrum without reporters: reporter
        abundances are summed and the MS1 abundance is the largest.
        Rejected PSMs and those PD excluded from its quantification are left out.
        """
        # Added in value order: a window adds the rows of a partition in no fixed order, which can change the last bit of a sum.
        sums = [
            f'list_sum(list_sort(list(TRY_CAST("{column}" AS DOUBLE)) OVER g)) AS "_channel_{position}"'
            for position, column in enumerate(self._channels)
        ]
        ms1_sql = f'MAX(TRY_CAST("{ms1}" AS DOUBLE)) OVER g' if ms1 else "CAST(NULL AS DOUBLE)"
        # Every protein a PSM of the precursor maps to, and every master protein, as one PSM may map to more than another.
        lists = []
        for field, alias in (("protein_accessions", "_mapped"), ("anchor_protein", "_masters")):
            column = self._resolved.get(field)
            lists.append(f'list("{column}") OVER g AS {alias}' if column else f"CAST(NULL AS VARCHAR[]) AS {alias}")
        aggregates = [*sums, f"{ms1_sql} AS _ms1", "COUNT(*) OVER g AS _psm_count", *lists]
        ambiguity = self._resolved.get("psm_ambiguity")
        used = [f"COALESCE(\"{ambiguity}\", '') <> 'Rejected'"] if ambiguity else []
        quan_info = self._resolved.get("quan_info")
        if quan_info:
            # The PSMs PD left out of its own quantification: "Excluded by Method"
            used.append(f"lower(replace(COALESCE(\"{quan_info}\", ''), ' ', '')) NOT LIKE 'excludedby%'")
        spectrum = "_run, _scan" if self._channels else f"_run, _scan, {self._optional_double('observed_mz')}"
        return sql_build(
            _FEATURE_SQL,
            aggregates=", ".join(aggregates),
            used=" AND ".join(used) or "true",
            spectrum=spectrum,
            candidate=self._candidate_order(),
        )

    def _feature_table(self, batch: pa.RecordBatch, schema: pa.Schema) -> Optional[pa.Table]:
        """The features of *batch* on *schema*: those of the precursors with a quantity."""
        quantified = self._quantities(batch)[0]
        if not quantified.all():
            batch = batch.filter(pa.array(quantified))
        batch = batch.append_column("_master_cells", _joined(batch.column("_masters")))
        batch = batch.append_column("_mapped_cells", _joined(batch.column("_mapped")))
        anchor_column = self._resolved.get("anchor_protein")
        found = self._kept_rows(
            batch,
            [
                (["_sequence", "_modifications", "_charge"], self._peptide),
                *self.row_checks(),
                ([*filter(None, [anchor_column]), "_master_cells", "_mapped_cells"], self._proteins),
            ],
            "Proteome Discoverer feature",
        )
        if found is None:
            return None
        batch, [(peptides, peptide_values), _, missed, (proteins, protein_values)] = found
        self._track_scores([{"modifications": value[1]} for value in peptide_values])
        self._note_peptides(batch.column("_sequence").to_pylist(), peptides, peptide_values, proteins, protein_values)
        columns = BatchColumns(batch, schema)
        types = columns.types
        for position, field in enumerate(("peptidoform", "modifications", "calculated_mz")):
            columns[field] = taken([value[position] for value in peptide_values], peptides, types[field])
        for position, field in enumerate(("pg_accessions", "anchor_protein", "unique", "is_group_unique", "gg_names")):
            columns[field] = taken([value[position] for value in protein_values], proteins, types[field])
        apex_column = self._resolved.get("apex_rt")
        columns |= self.spectrum_columns(batch, types, missed, floats(batch, apex_column) if apex_column else None)
        keep, values, names, higher = self.score_columns(batch)
        # On a feature the precursor's share of the isolation window is a column, not a score (scores.md).
        self._discovered_scores.update(name for name, present in zip(names[:-1], keep[:, :-1].any(axis=0)) if present)
        columns["additional_scores"] = score_entries(
            types["additional_scores"], keep[:, :-1], values[:, :-1], names[:-1], higher[:-1]
        )
        columns["parent_ion_fraction"] = pa.array(values[:, -1], mask=~keep[:, -1]).cast(types["parent_ion_fraction"])
        columns |= self._intensities(batch, types)
        columns |= {
            "sequence": batch.column("_sequence").cast(types["sequence"]),
            "charge": batch.column("_charge").cast(types["charge"]),
            "precursor_qvalue": batch.column("_qvalue").cast(types["precursor_qvalue"]),
            "is_decoy": pa.array(np.zeros(batch.num_rows, dtype=bool)),
            "id_run_file_name": batch.column("_run").cast(types["id_run_file_name"]),
            "identification_type": pa.repeat("direct", batch.num_rows).cast(types["identification_type"]),
        }
        return columns.table()

    def _quantities(self, batch: pa.RecordBatch) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
        """Whether each precursor has a quantity, its largest MS1 abundance (NaN for none) and its reporter sums.

        A label-free precursor has one with an MS1 abundance; a reporter one with any channel above zero.
        """
        ms1 = batch.column("_ms1").to_numpy(zero_copy_only=False)
        ms1 = np.where(ms1 > 0, ms1, np.nan)
        if not self._channels:
            return ~np.isnan(ms1), ms1, None
        values = matrix(
            [batch.column(f"_channel_{position}").to_numpy(zero_copy_only=False) for position in range(len(self._channels))],
            batch.num_rows,
        )
        return (values > 0).any(axis=1), ms1, values

    def _intensities(self, batch: pa.RecordBatch, types: dict) -> dict[str, pa.Array]:
        """intensities and additional_intensities: the MS1 abundance with the spectral count, or the reporter sums with it."""
        _, ms1, values = self._quantities(batch)
        kind, additional = types["intensities"], types["additional_intensities"]
        if values is None:
            label = pa.repeat("LFQ", batch.num_rows)
            counts = batch.column("_psm_count").to_numpy(zero_copy_only=False).astype(np.float64)
            return {
                "intensities": single_entry_lists(kind, label, ms1),
                "additional_intensities": additional_lists(
                    additional, label, named_entries(additional, "spectral_count", counts, np.ones(batch.num_rows, dtype=bool))
                ),
            }
        labels = np.array(list(self._channels.values()), dtype=object)
        present = values > 0
        quantified = pa.array(labels[present.argmax(axis=1)], pa.string())
        return {
            "intensities": entry_lists(
                kind, np.ones(values.shape, dtype=bool), {"label": labels, "intensity": np.where(present, values, np.nan)}
            ),
            "additional_intensities": additional_lists(
                additional, quantified, named_entries(additional, "ms1_intensity", ms1, ~np.isnan(ms1))
            ),
        }

    def _peptide(self, row: dict) -> tuple:
        """Peptidoform, modifications and calculated m/z of a precursor."""
        sequence, charge = row["_sequence"], row["_charge"]
        peptidoform, modifications = peptide_identity(sequence, row["_modifications"])
        return peptidoform, modifications, compute_precursor_mz(peptidoform, None if pd.isna(charge) else int(charge))

    def _proteins(self, row: dict) -> tuple:
        """pg_accessions, anchor_protein, unique, is_group_unique and gg_names of a precursor, and the proteins it maps to.

        Its master proteins and those of its PSMs, and the proteins they map to: none when no
        PSM lists any. A master protein of any PSM is one the peptide maps to, also where that
        PSM lists no proteins.
        """
        masters = split_accessions(row.get(self._resolved.get("anchor_protein")))
        known = set(split_accessions(row["_master_cells"]))
        mapped = set(split_accessions(row["_mapped_cells"]))
        mapped = sorted(mapped | known) if mapped else []
        anchor = masters[0] if masters else None
        members = self._protein_groups.get(anchor) or masters
        unique, specific = peptide_specificity(mapped, members, self._groups_of, known=known)
        gene = self._genes.get(anchor)
        pg_accessions = [{"accession": accession, "start": None, "end": None, "pre": None, "post": None} for accession in members]
        return pg_accessions or None, anchor, unique, specific, [gene] if gene else None, mapped

    def _note_peptides(
        self, sequences: list[str], peptides: np.ndarray, peptide_values: list, proteins: np.ndarray, protein_values: list
    ) -> None:
        """Add the proteins each precursor maps to to its peptidoform's in the pepmap."""
        for sequence, peptide, protein in zip(sequences, peptides, proteins):
            mapped = protein_values[protein][5]
            if mapped:
                self._pepmap.setdefault(peptide_values[peptide][0], (sequence, set()))[1].update(mapped)
