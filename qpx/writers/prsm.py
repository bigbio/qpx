"""PrsmWriter — writes prsm.parquet files."""

from qpx.core.data import PrsmSchema
from qpx.writers.base import BaseWriter


class PrsmWriter(BaseWriter):
    """Write prsm.parquet files, one row per proteoform-spectrum match.

    ``prsm_id`` is the primary key: a producer id is kept, and a row without one
    derives it from the ``identity_composite`` (run, scan, peptidoform, charge).
    """

    _schema_class = PrsmSchema
