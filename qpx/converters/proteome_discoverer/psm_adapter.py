"""Proteome Discoverer ``PSMs.txt`` to the psm view."""

from __future__ import annotations

import re
from typing import Optional

import numpy as np
import pyarrow as pa

from qpx.converters.columnar import BatchColumns, taken
from qpx.converters.localization import localize_modifications
from qpx.converters.proteome_discoverer.reports import PdPsmTable, peptide_identity, score_entries, split_accessions
from qpx.converters.ptm import compute_precursor_mz, modification_tag
from qpx.core.lazy_pandas import pd
from qpx.writers.psm import PsmWriter

_SITE_PROBABILITIES = re.compile(r"^ptmRS:? (.+) Site Probabilities$")
_SITE = re.compile(r"\((\d+)\):\s*([\d.]+)")


def _ptmrs_sites(row: dict, columns: dict[str, str]) -> dict[str, dict[int, float]]:
    """Per-site probabilities of ptmRS, ``S(2): 0.1; T(4): 99.3``, by canonical tag."""
    sites = {}
    for column, tag in columns.items():
        text = row.get(column)
        if text:
            sites[tag] = {int(position): float(value) / 100 for position, value in _SITE.findall(text)}
    return sites


class ProteomeDiscovererPsmAdapter(PdPsmTable):
    """Write one psm row per run, scan, peptidoform and charge."""

    _site_columns: dict[str, str] = {}

    def convert(self, output_path: str, *, rank1_only: bool = False, chunksize: int = 20_000) -> None:
        """Write the loaded PSMs; of the hits an engine repeats on one spectrum, the best one stays."""
        columns = self.get_table_columns("pd_psms")
        self._site_columns = {
            column: modification_tag(match.group(1)) for column in columns if (match := _SITE_PROBABILITIES.match(column))
        }
        rank_filter = "WHERE _rank = 1" if rank1_only else ""
        # A window holds the rows it orders, so it orders their keys alone; it returns them in
        # no fixed order, so the PSMs it keeps are written in the order of the export.
        query = f"""SELECT * FROM pd_psms WHERE _row IN (
                SELECT _row FROM pd_psms {rank_filter}
                QUALIFY row_number() OVER (
                    PARTITION BY _run, _scan, _sequence, _modifications, _charge ORDER BY {self._candidate_order()}) = 1)
            ORDER BY _row"""
        with PsmWriter(output_path, creator="proteome_discoverer", struct_tables="proteome_discoverer") as writer:
            schema = writer.record_schema
            for batch in self._query_batched(query, chunksize):
                table = self._psm_table(batch, schema)
                if table is not None:
                    writer.write_record_table(table)

    def _psm_table(self, batch: pa.RecordBatch, schema: pa.Schema) -> Optional[pa.Table]:
        """The PSMs of *batch* on *schema*."""
        found = self._kept_rows(
            batch,
            [(["_sequence", "_modifications", "_charge", *self._site_columns], self._peptide), *self.row_checks()],
            "Proteome Discoverer PSM",
        )
        if found is None:
            return None
        batch, [(peptides, peptide_values), _, missed] = found
        columns = BatchColumns(batch, schema)
        types = columns.types
        for position, field in enumerate(("peptidoform", "modifications", "modification_candidates", "calculated_mz")):
            columns[field] = taken([value[position] for value in peptide_values], peptides, types[field])
        self._track_scores([{"modifications": value[1]} for value in peptide_values])
        columns |= self.spectrum_columns(batch, types, missed)
        keep, values, names, higher = self.score_columns(batch)
        self._discovered_scores.update(name for name, present in zip(names, keep.any(axis=0)) if present)
        columns["additional_scores"] = score_entries(types["additional_scores"], keep, values, names, higher)
        r = self._resolved
        cv_columns = [column for column in (r.get("identifying_node"), r.get("psm_ambiguity")) if column]
        columns.distinct(("cv_params",), cv_columns, lambda row: (self._cv_params(row),))
        protein_column = r.get("protein_accessions")
        columns.distinct(
            ("protein_accessions",),
            [protein_column] if protein_column else [],
            lambda row: (split_accessions(row.get(protein_column)) or None,),
        )
        confidence_column = r.get("confidence")
        # PD's High confidence is the strict target FDR of its validator node.
        columns.distinct(
            ("pass_threshold",),
            [confidence_column] if confidence_column else [],
            lambda row: ((row.get(confidence_column) == "High") if row.get(confidence_column) else None,),
        )
        columns |= {
            "sequence": batch.column("_sequence").cast(types["sequence"]),
            "charge": batch.column("_charge").cast(types["charge"]),
            "qvalue": batch.column("_qvalue").cast(types["qvalue"]),
            "is_decoy": pa.array(np.zeros(batch.num_rows, dtype=bool)),
        }
        return columns.table()

    def _peptide(self, row: dict) -> tuple:
        """Peptidoform, modifications with their ptmRS site probabilities, candidate sites and calculated m/z of a PSM."""
        sequence, charge = row["_sequence"], row["_charge"]
        peptidoform, modifications = peptide_identity(sequence, row["_modifications"])
        modifications, candidates = localize_modifications(modifications, sequence, _ptmrs_sites(row, self._site_columns))
        return peptidoform, modifications, candidates, compute_precursor_mz(peptidoform, None if pd.isna(charge) else int(charge))

    def _cv_params(self, row: dict) -> list[dict] | None:
        params = [
            {"cv_name": name, "cv_value": str(value)}
            for field, name in (("identifying_node", "identifying_node"), ("psm_ambiguity", "psm_ambiguity"))
            if (value := row.get(self._resolved.get(field)))
        ]
        return params or None
