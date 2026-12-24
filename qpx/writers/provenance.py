"""ProvenanceWriter — writes provenance.parquet files."""

from __future__ import annotations

from pathlib import Path

import pyarrow.parquet as pq

from qpx.core.data import ProvenanceSchema
from qpx.writers.base import BaseWriter


class ProvenanceWriter(BaseWriter):
    _schema_class = ProvenanceSchema


def append_provenance_step(source: Path, destination: Path, step: dict) -> None:
    """Write the steps of the file *source*, if there is one, and *step* as the last one to *destination*.

    The steps of a merged dataset keep their ``source_dataset``.
    """
    schema = ProvenanceSchema.get_arrow_schema()
    earlier = pq.read_table(source) if source.is_file() else schema.empty_table()
    steps = earlier.to_pylist()
    order = max((row["step_order"] for row in steps), default=0) + 1
    extra = ProvenanceSchema.extension_columns(earlier.column_names)
    with ProvenanceWriter(destination, creator="qpx", extra_columns=extra) as writer:
        writer.write_batch([*steps, {**step, "step_order": order}])
