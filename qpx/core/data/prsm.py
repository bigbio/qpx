"""PrSM data structure — proteoform-spectrum matches of top-down proteomics."""

from qpx.core.data.base import BaseStructure
from qpx.core.data.loader import load_schema
from qpx.core.query import _escape_sql_string

PrsmSchema = load_schema("prsm")  # pylint: disable=invalid-name


class Prsm(BaseStructure):
    """Proteoform-spectrum matches (PrSMs) from top-down identification searches.

    One row per spectrum matched to an intact proteoform. Rows of one proteoform
    share ``proteoform_composition_id``; the proteoform itself (sequence, termini and
    modification combination) is a row of the ``proteoform_composition`` view.
    """

    _schema_class = PrsmSchema

    def by_proteoform_composition(self, proteoform_composition_id: int) -> "Prsm":
        """Every spectrum of one proteoform."""
        return self.filter(f"proteoform_composition_id = {int(proteoform_composition_id)}")

    def by_protein(self, protein: str) -> "Prsm":
        """Filter PrSMs by protein accession (searches within the array)."""
        return self.filter(f"list_contains(protein_accessions, '{_escape_sql_string(protein)}')")

    def by_run(self, run_file_name: str) -> "Prsm":
        """Filter PrSMs by run file."""
        return self.filter(f"run_file_name = '{_escape_sql_string(run_file_name)}'")

    def confident(self, max_qvalue: float = 0.01) -> "Prsm":
        """Filter to target PrSMs at or below a PrSM-level q-value; a PrSM without one is left out."""
        return self.filter(f"is_decoy = false AND qvalue <= {float(max_qvalue)}")

    def targets_only(self) -> "Prsm":
        """Filter to target PrSMs only (exclude decoys)."""
        return self.filter("is_decoy = false")
