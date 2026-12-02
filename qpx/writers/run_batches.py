"""Batches of runs: a view's runs in name order, cut into batches of about a fixed number of rows."""

from __future__ import annotations

from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from qpx.core.engine import create_connection
from qpx.core.sql import escape_path, sql_build, validate_identifier
from qpx.writers.encoding import ROW_GROUP_ROWS, SampledParquetWriter
from qpx.writers.parallel_parquet import release_freed_memory

# The sort key "run_batch" cuts the runs, in name order, into batches of about
# RUN_BATCH_GROUPS row groups and sorts by batch first, so that one run is read from
# the groups of its batch and one protein from a group or two per batch; a view of one
# batch is sorted by the other keys alone. On PXD030304 (26.3 million pg rows of 5,798
# runs, 214 row groups) one run of pg sorted by protein was read from every row group,
# and by run batch from 9; one protein from 1, and by run batch from 50.
RUN_BATCH = "run_batch"
RUN_BATCH_GROUPS = 8

# Each run's batch: runs in name order, numbered by the rows of the runs before them,
# so a batch holds about $rows rows and never splits a run.
_RUN_BATCHES = (
    "SELECT run, (sum(n) OVER (ORDER BY run ROWS UNBOUNDED PRECEDING) - n) // $rows AS batch "
    "FROM (SELECT v.$run AS run, count(*) AS n FROM read_parquet('$source') AS v GROUP BY ALL)"
)


def run_batches_sql(source: Path, run: str, rows: int) -> str:
    """Each run of *source* with its batch, *run* being a column or expression of the alias ``v``."""
    return sql_build(_RUN_BATCHES, rows=str(int(rows)), run=run, source=escape_path(source))


def sort_run_batches(path: Path, run: str, keys: tuple[str, ...], *, row_group_size: int = ROW_GROUP_ROWS) -> None:
    """Sort the view at *path* by run batch and then *keys*, flat columns of which the last is unique.

    The batches are those of :data:`RUN_BATCH`, by the flat column *run*, which no row may
    leave null. Each batch is read and sorted on its own, so the sort holds one batch in
    memory; a converter that wrote the rows of a run together reads few row groups beyond
    the batch's own. The footer is kept, and the memory the sort freed is returned.
    """
    footer = {key: value for key, value in (pq.read_metadata(path).metadata or {}).items() if key != b"ARROW:schema"}
    schema = pq.read_schema(path).with_metadata(footer)
    with create_connection() as con:
        runs = con.sql(run_batches_sql(path, validate_identifier(run), RUN_BATCH_GROUPS * row_group_size)).fetchall()
    ranges: dict[int, list[str]] = {}
    for name, batch in sorted(runs):
        ranges.setdefault(batch, [name, name])[1] = name
    staged = path.with_name(f".{path.name}.sorting")
    with SampledParquetWriter(staged, schema, footer.get(b"compression_format", b"zstd").decode()) as writer:
        for first, last in ranges.values():
            writer.write_table(_sorted_batch(path, schema, run, (first, last), keys))
    staged.replace(path)
    release_freed_memory()


def _sorted_batch(path: Path, schema: pa.Schema, run: str, runs: tuple[str, str], keys: tuple[str, ...]) -> pa.Table:
    """The rows of *path* whose *run* lies within *runs*, sorted by *keys*, with *schema*."""
    # Read on this thread, whose freed pages release_freed_memory() returns: pages freed
    # by Arrow's reader threads stayed with them and added to the peak of the views
    # converted after this one (DIA-NN under --max-memory 900MB on 270 runs: 74 MB, over
    # the limit). On 26.3 million pg rows the sort took 12.5 s instead of 10.5 s.
    table = pq.read_table(path, filters=[(run, ">=", runs[0]), (run, "<=", runs[1])], use_threads=False)
    table = table.sort_by([(key, "ascending") for key in keys])
    return pa.Table.from_arrays(table.select(schema.names).columns, schema=schema)
