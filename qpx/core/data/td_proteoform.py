"""TdProteoform data structure — intact proteoforms of top-down proteomics."""

from qpx.core.data.base import BaseStructure
from qpx.core.data.loader import load_schema
from qpx.core.query import _escape_sql_string

TdProteoformSchema = load_schema("td_proteoform")  # pylint: disable=invalid-name


class TdProteoform(BaseStructure):
    """Intact proteoforms, one row per proteoform per quantification unit.

    A proteoform is a protein's termini and the combination of modifications on
    one molecule. ``prsm.proteoform_id`` names the row, so the spectra that
    support a proteoform are one query away.
    """

    _schema_class = TdProteoformSchema

    def by_protein(self, protein: str) -> "TdProteoform":
        """Filter proteoforms by protein accession."""
        return self.filter(f"protein_accession = '{_escape_sql_string(protein)}'")

    def by_run(self, run_file_name: str) -> "TdProteoform":
        """Filter proteoforms quantified in a run (searches within ``grouped_runs``)."""
        return self.filter(f"list_contains(grouped_runs, '{_escape_sql_string(run_file_name)}')")

    def confident(self, max_qvalue: float = 0.05) -> "TdProteoform":
        """Proteoforms at a proteoform-level q-value cutoff (rows without one are left out)."""
        return self.filter(f"is_decoy = false AND proteoform_qvalue <= {float(max_qvalue)}")

    def targets_only(self) -> "TdProteoform":
        """Filter to target proteoforms (exclude decoys)."""
        return self.filter("is_decoy = false")
