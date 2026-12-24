"""MzWriter — writes mz.parquet files."""

from qpx.core.data import MzSchema
from qpx.writers.base import BaseWriter

ACQUISITION_START_FOOTER_KEY = b"acquisition_start"


class MzWriter(BaseWriter):
    _schema_class = MzSchema
    _row_footer_keys = (*BaseWriter._row_footer_keys, ACQUISITION_START_FOOTER_KEY)
