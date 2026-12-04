"""ProteoformCompositionWriter — writes proteoform_composition.parquet files."""

from qpx.core.data import ProteoformCompositionSchema
from qpx.writers.base import BaseWriter


class ProteoformCompositionWriter(BaseWriter):
    """Write proteoform_composition.parquet files, one row per proteoform.

    ``proteoform_id`` is the primary key: a producer id is kept, and a row
    without one derives it from the ``identity_composite`` (protein, sequence,
    termini and modification signature).
    """

    _schema_class = ProteoformCompositionSchema
