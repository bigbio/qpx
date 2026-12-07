"""Batches of runs: a view's runs in name order, cut into batches of about a fixed number of rows."""

from __future__ import annotations

import tempfile
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from pyarrow import ipc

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

# The memory sorting a batch takes beside what the process holds, in times the Arrow size of its
# rows: the rows read from their parts, their sorted copy and the row groups being encoded.
# The DIA-NN pg views of 689 and 270 runs, converted under --max-memory 900MB, took 252 to 262
# and 175 to 190 MB of the 338 to 416 MB the limit left. Sorting in a process that has written
# nothing before takes about 210 MB more, the pages the threads encoding row groups keep.
_SORT_BYTES_PER_BYTE = 3

# Parts of batches, compressed and read on the thread that sorts (see release_freed_memory).
_PART_WRITE = ipc.IpcWriteOptions(compression="lz4", use_threads=False)
_PART_READ = ipc.IpcReadOptions(use_threads=False)

# Each run's batch: runs in name order, numbered by the rows of the runs before them,
# so a batch holds about $rows rows and never splits a run.
_RUN_BATCHES = (
    "SELECT run, (sum(n) OVER (ORDER BY run ROWS UNBOUNDED PRECEDING) - n) // $rows AS batch "
    "FROM (SELECT v.$run AS run, count(*) AS n FROM read_parquet('$source') AS v GROUP BY ALL)"
)


def run_batches_sql(source: Path, run: str, rows: int) -> str:
    """Each run of *source* with its batch, *run* being a column or expression of the alias ``v``."""
    return sql_build(_RUN_BATCHES, rows=str(int(rows)), run=run, source=escape_path(source))


def sort_run_batches(
    path: Path, run: str, keys: tuple[str, ...], *, row_group_size: int = ROW_GROUP_ROWS, memory: int | None = None
) -> None:
    """Sort the view at *path* by run batch and then *keys*, flat columns of which the last is unique.

    The batches are those of :data:`RUN_BATCH`, by the flat column *run*, which no row may
    leave null. One pass cuts each row group into files of its batches beside *path*, and each
    batch is then read and sorted on its own, so the sort reads every row group once, whatever
    order the rows were written in, and holds one batch in memory. With *memory*, the bytes
    the sort may take, a batch holds half the rows of :data:`RUN_BATCH`, or a quarter, and so on,
    when sorting more would take more, by the Arrow size of the rows of the first row group:
    a little more or less memory gives the same batches. The footer is kept, and the memory
    the sort freed is returned.
    """
    footer = {key: value for key, value in (pq.read_metadata(path).metadata or {}).items() if key != b"ARROW:schema"}
    schema = pq.read_schema(path).with_metadata(footer)
    source = pq.ParquetFile(path)
    rows = RUN_BATCH_GROUPS * row_group_size
    if memory is not None:
        group = source.read_row_group(0, use_threads=False)
        fit = memory * group.num_rows // (_SORT_BYTES_PER_BYTE * group.nbytes)
        del group
        release_freed_memory()
        while rows > max(fit, 1):
            rows //= 2
    with create_connection() as con:
        runs = con.sql(run_batches_sql(path, validate_identifier(run), rows)).fetchall()
    names, batches = pa.array([name for name, _ in runs]), pa.array([batch for _, batch in runs])
    # Beside *path*, so that the sorted file replaces it in place; a stopped sort leaves nothing.
    with tempfile.TemporaryDirectory(prefix=f".{path.name}.", dir=path.parent) as work:
        parts, staged = Path(work, "parts"), Path(work, "sorted.parquet")
        # Read on this thread, whose freed pages release_freed_memory() returns: pages freed
        # by Arrow's reader threads stayed with them and added to the peak of the views
        # converted after this one (DIA-NN under --max-memory 900MB on 270 runs: 74 MB, over the limit).
        for index in range(source.num_row_groups):
            group = source.read_row_group(index, use_threads=False)
            batch = pc.take(batches, pc.index_in(group[run], names))
            numbers = pc.unique(batch).to_pylist()
            for number in numbers:
                folder = Path(parts, str(number))
                folder.mkdir(parents=True, exist_ok=True)
                with ipc.new_file(folder / f"{index}.arrow", group.schema, options=_PART_WRITE) as file:
                    file.write_table(group if len(numbers) == 1 else group.filter(pc.equal(batch, number)))
            del group
        # Closed before the sorted copy replaces it: Windows refuses to replace a file that is open.
        source.close()
        release_freed_memory()
        with SampledParquetWriter(staged, schema, footer.get(b"compression_format", b"zstd").decode()) as writer:
            for folder in sorted(parts.iterdir(), key=lambda folder: int(folder.name)):
                table = pa.concat_tables(
                    ipc.open_file(pa.OSFile(str(part)), options=_PART_READ).read_all() for part in folder.iterdir()
                ).sort_by([(key, "ascending") for key in keys])
                writer.write_table(
                    pa.Table.from_arrays(table.select(schema.names).columns, schema=schema), row_group_size=row_group_size
                )
                del table
                release_freed_memory()
        staged.replace(path)
    release_freed_memory()
