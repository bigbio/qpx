"""TdProteoformWriter — writes td_proteoform.parquet files."""

from qpx.core.data import TdProteoformSchema
from qpx.writers.base import BaseWriter


class TdProteoformWriter(BaseWriter):
    """Write td_proteoform.parquet files, one row per proteoform per quantification unit.

    ``proteoform_id`` is the primary key: a producer id is kept, and a row
    without one derives it from the ``identity_composite`` (protein, termini,
    peptidoform, grouped runs, label).
    """

    _schema_class = TdProteoformSchema
