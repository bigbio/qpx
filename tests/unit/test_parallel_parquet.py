"""ParallelParquetWriter writes the bytes one pyarrow writer writes."""

from __future__ import annotations

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from qpx.core.engine import duckdb_defaults
from qpx.writers import parallel_parquet
from qpx.writers.encoding import parquet_write_options
from qpx.writers.parallel_parquet import ParallelParquetWriter, encoding_threads

pytestmark = pytest.mark.skipif(
    not hasattr(pq.ParquetWriter, "add_key_value_metadata"), reason="the parallel writer needs pyarrow 17"
)

_SCHEMA = pa.schema(
    [
        ("id", pa.int64()),
        ("name", pa.string()),
        ("score", pa.float64()),
        ("runs", pa.list_(pa.struct([("run", pa.string()), ("value", pa.float32())]))),
    ]
)


def _table(start: int, rows: int) -> pa.Table:
    ids = range(start, start + rows)
    columns = {
        "id": list(ids),
        "name": [f"P{i % 37:05d}" if i % 11 else None for i in ids],
        "score": [i / 7 for i in ids],
        "runs": [[{"run": f"r{i % 3}", "value": i}] * (i % 4) for i in ids],
    }
    return pa.table(columns, schema=_SCHEMA)


def _write(writer, tables: list[pa.Table], metadata: list[dict]) -> None:
    for table in tables:
        writer.write_table(table, row_group_size=256)
    for entries in metadata:
        writer.add_key_value_metadata(entries)
    writer.close()


@pytest.mark.parametrize("threads", [1, 3])
@pytest.mark.parametrize("page_index", [True, False])
def test_parallel_writer_writes_the_file_of_one_writer(tmp_path, threads, page_index):
    """Row groups cut across chunks, an empty table and footer keys added give the bytes of one writer."""
    first = pa.concat_tables([_table(0, 700), _table(700, 450)])
    tables = [first, _table(1150, 0), _table(1150, 1300)]
    options = parquet_write_options(first.schema, "zstd", sample=first)
    options.update(write_page_index=page_index, sorting_columns=[pq.SortingColumn(0)])
    metadata = [{"scan_format": "a"}, {"scan_format": "b", "creator": "test"}]

    _write(pq.ParquetWriter(tmp_path / "one.parquet", first.schema, **options), tables, metadata)
    _write(ParallelParquetWriter(tmp_path / "many.parquet", first.schema, threads, **options), tables, metadata)

    written = (tmp_path / "many.parquet").read_bytes()
    assert written == (tmp_path / "one.parquet").read_bytes()
    assert pq.ParquetFile(tmp_path / "many.parquet").metadata.num_row_groups == 12
    assert pq.read_table(tmp_path / "many.parquet").equals(pa.concat_tables(tables))


def test_parallel_writer_without_rows_writes_the_file_of_one_writer(tmp_path):
    schema = _table(0, 1).schema
    options = parquet_write_options(schema, "zstd", sample=None)

    _write(pq.ParquetWriter(tmp_path / "one.parquet", schema, **options), [], [])
    _write(ParallelParquetWriter(tmp_path / "many.parquet", schema, 2, **options), [], [])

    assert (tmp_path / "many.parquet").read_bytes() == (tmp_path / "one.parquet").read_bytes()


@pytest.mark.parametrize("group_rows", [3000, 1500])
def test_parallel_writer_encodes_few_row_groups_a_column_at_a_time(tmp_path, monkeypatch, group_rows):
    """Row groups too few to keep the threads busy are encoded column by column, into the bytes of one writer."""
    monkeypatch.setattr(parallel_parquet, "_COLUMN_SPLIT_BYTES", 0)
    encoded = []
    encode = ParallelParquetWriter._encode
    monkeypatch.setattr(
        ParallelParquetWriter, "_encode", lambda self, table, schema: encoded.append(schema.names) or encode(self, table, schema)
    )
    table = _table(0, 3000)
    options = parquet_write_options(table.schema, "zstd", sample=table)
    options.update(sorting_columns=[pq.SortingColumn(2)])

    for writer in (
        pq.ParquetWriter(tmp_path / "one.parquet", table.schema, **options),
        ParallelParquetWriter(tmp_path / "many.parquet", table.schema, 4, **options),
    ):
        writer.write_table(table, row_group_size=group_rows)
        writer.add_key_value_metadata({"scan_format": "a"})
        writer.close()

    assert (tmp_path / "many.parquet").read_bytes() == (tmp_path / "one.parquet").read_bytes()
    assert sorted(encoded) == sorted([[name] for name in table.schema.names] * (3000 // group_rows))


def test_parallel_writer_raises_a_failed_write_once(tmp_path):
    """A row group that fails to encode raises at a write, and close() then only releases the file."""
    table = _table(0, 10)
    writer = ParallelParquetWriter(
        tmp_path / "x.parquet", table.schema, 1, **parquet_write_options(table.schema, "zstd", sample=table)
    )

    with pytest.raises(ValueError, match="schema"):
        writer.write_table(table.drop_columns(["score"]), row_group_size=4)
    writer.close()


def test_encoding_threads_follow_the_command_cpus():
    with duckdb_defaults(threads=2):
        assert encoding_threads() == 2
