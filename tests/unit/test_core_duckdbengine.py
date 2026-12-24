"""Tests for QPX core layer: DuckDBEngine, LazyQuery, QueryResult, Parquet I/O."""

import os

import duckdb
import pandas as pd
import pyarrow as pa
import pytest

from qpx.core.convert import QueryResult
from qpx.core.engine import DuckDBEngine, create_connection, create_engine, duckdb_defaults, scratch_connection
from qpx.core.parquet_io import (
    parquet_row_count,
    read_parquet_metadata,
    read_parquet_schema,
)
from qpx.core.query import LazyQuery


def test_duckdb_engine(feature_parquet, tmp_path):
    """Engine: create, custom config, register parquet, context manager, params."""
    # Basic creation
    engine = DuckDBEngine()
    try:
        result = engine.execute("SELECT 42 AS answer")
        assert result.fetchone()[0] == 42
    finally:
        engine.close()

    # Custom memory and threads
    engine = DuckDBEngine(memory_limit="1GB", threads=2)
    try:
        result = engine.execute("SELECT current_setting('threads') AS t")
        assert int(result.fetchone()[0]) == 2
    finally:
        engine.close()

    # Register parquet creates view
    engine = DuckDBEngine()
    try:
        engine.register_parquet("feature", feature_parquet)
        count = engine.execute("SELECT COUNT(*) FROM feature").fetchone()[0]
        assert count == 3
    finally:
        engine.close()

    # Register replaces existing
    from qpx.writers import FeatureWriter
    from tests.conftest import make_feature_record

    path2 = tmp_path / "other.feature.parquet"
    with FeatureWriter(path2) as w:
        w.write_batch([make_feature_record()])

    engine = DuckDBEngine()
    try:
        engine.register_parquet("feature", feature_parquet)
        assert engine.execute("SELECT COUNT(*) FROM feature").fetchone()[0] == 3
        engine.register_parquet("feature", path2)
        assert engine.execute("SELECT COUNT(*) FROM feature").fetchone()[0] == 1
    finally:
        engine.close()

    # Context manager
    with DuckDBEngine() as engine:
        assert engine.execute("SELECT 1").fetchone()[0] == 1

    # Factory function
    engine = create_engine(memory_limit="2GB", threads=1)
    try:
        assert isinstance(engine, DuckDBEngine)
        assert engine.execute("SELECT 'ok'").fetchone()[0] == "ok"
    finally:
        engine.close()

    # Parameterized queries
    engine = DuckDBEngine()
    try:
        assert engine.execute("SELECT ? + ? AS sum", [10, 20]).fetchone()[0] == 30
    finally:
        engine.close()


@pytest.mark.skipif(not hasattr(os, "sched_getaffinity"), reason="no CPU affinity API")
def test_default_threads_follow_cpu_affinity(monkeypatch):
    """Without a thread count, DuckDB is kept to the CPUs the process may run on."""
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {0})
    engine = DuckDBEngine()
    try:
        assert engine.execute("SELECT current_setting('threads')").fetchall()[0][0] == 1
    finally:
        engine.close()


def test_memory_limit_bytes_reads_a_limit_as_duckdb_does():
    """A --max-memory value is read in DuckDB's units, and one DuckDB's SET would not take raises."""
    from qpx.core.engine import memory_limit_bytes

    assert memory_limit_bytes("2GiB") == 2 << 30
    assert memory_limit_bytes("1488MB") == memory_limit_bytes("1488m") == 1488 * 10**6
    assert memory_limit_bytes("1e9B") == pytest.approx(1e9, rel=1e-3)
    with pytest.raises(ValueError, match="memory_limit"):
        memory_limit_bytes("2 GB")


def test_memory_limit_bytes_reads_a_limit_on_the_calling_thread(monkeypatch):
    """The database that reads a --max-memory value starts no thread, which would keep a malloc arena before the estimate."""
    from qpx.core import engine

    settings = []
    connect = duckdb.connect

    def recording_connect(*args, **kwargs):
        conn = connect(*args, **kwargs)
        query = "SELECT name, value FROM duckdb_settings() WHERE name IN ('threads', 'async_threads')"
        settings.append(dict(conn.execute(query).fetchall()))
        return conn

    monkeypatch.setattr(engine.duckdb, "connect", recording_connect)
    engine.memory_limit_bytes("16GB")
    assert settings and all(s["threads"] == "1" and s.get("async_threads", "0") == "0" for s in settings)


def test_command_resources_reach_connections_opened_in_the_block(tmp_path):
    """duckdb_defaults sets memory, threads and the spill folder of connections without their own, until the block ends."""
    spill = tmp_path / "it's a [spill] dir"
    settings = "SELECT current_setting('memory_limit'), current_setting('threads'), current_setting('temp_directory')"
    with duckdb_defaults(memory_limit="1GiB", threads=1, temp_directory=spill):
        engine = DuckDBEngine()
        own = create_connection(threads=2)
    try:
        assert engine.execute(settings).fetchall()[0] == ("1.0 GiB", 1, str(spill))
        assert own.execute("SELECT current_setting('threads')").fetchall()[0][0] == 2
    finally:
        engine.close()
        own.close()
    after = create_connection()
    try:
        assert after.execute("SELECT current_setting('temp_directory')").fetchall()[0][0] == ".tmp"
    finally:
        after.close()


def test_command_removes_the_spill_folder_it_left_empty(tmp_path, monkeypatch):
    """A spill folder created inside the block and left empty is removed; one that existed or holds files stays."""
    monkeypatch.chdir(tmp_path)
    kept, busy = tmp_path / "kept", tmp_path / "busy"
    kept.mkdir()
    # DuckDB creates the folder on its first spill, and DuckDB 2.0 can leave it behind empty.
    with duckdb_defaults():
        (tmp_path / ".tmp").mkdir()
    with duckdb_defaults(temp_directory=kept):
        pass
    with duckdb_defaults(temp_directory=busy):
        busy.mkdir()
        (busy / "spill.tmp").write_bytes(b"")
    assert not (tmp_path / ".tmp").exists()
    assert kept.is_dir() and busy.is_dir()


def test_short_queries_of_a_block_share_one_database_that_the_block_closes():
    """scratch_connection gives cursors on one database inside a block, closed at its end, and its own database outside."""
    with duckdb_defaults():
        first, second = scratch_connection(), scratch_connection()
        first.execute("CREATE TABLE shared AS SELECT 1 AS x")
        assert second.execute("SELECT x FROM shared").fetchall() == [(1,)]
        first.close()
    with pytest.raises(duckdb.ConnectionException):
        second.execute("SELECT 1")
    own, other = scratch_connection(), scratch_connection()
    try:
        own.execute("CREATE TABLE shared AS SELECT 1 AS x")
        with pytest.raises(duckdb.CatalogException):
            other.execute("SELECT x FROM shared")
    finally:
        own.close()
        other.close()


def test_lazy_query(feature_parquet):
    """LazyQuery: count, filter, execute, distinct_values."""
    engine = DuckDBEngine()
    engine.register_parquet("feature", feature_parquet)
    try:
        q = LazyQuery(engine, "feature")
        assert q.count() == 3
        assert q.filter("is_decoy = false").count() == 2

        rows = q.execute().fetchall()
        assert len(rows) == 3

        runs = q.distinct_values("run_file_name")
        assert set(runs) == {"run_01", "run_02"}
    finally:
        engine.close()


@pytest.mark.parametrize(
    ("list_column", "value_column"),
    [
        ("grouped_runs); DROP TABLE run; --", "run_file_name"),
        ("grouped_runs", "run_file_name); DROP TABLE pg; --"),
    ],
)
def test_join_list_membership_validates_column_names(list_column, value_column):
    """List-membership joins reject SQL passed as a column identifier."""
    with DuckDBEngine() as engine:
        left = LazyQuery(engine, "pg")
        right = LazyQuery(engine, "run")

        with pytest.raises(ValueError, match="Unsafe SQL identifier"):
            left.join_list_membership(
                right,
                list_column=list_column,
                value_column=value_column,
            )


def test_query_result(feature_parquet):
    """QueryResult: to_df, to_arrow, fetchone, fetchall, iter."""
    engine = DuckDBEngine()
    engine.register_parquet("feature", feature_parquet)
    try:
        # to_df
        result = QueryResult(engine.connection, "SELECT sequence, charge FROM feature")
        df = result.to_df()
        assert isinstance(df, pd.DataFrame)
        assert len(df) == 3
        assert "sequence" in df.columns

        # to_arrow
        result = QueryResult(engine.connection, "SELECT sequence, charge FROM feature")
        table = result.to_arrow()
        assert isinstance(table, pa.Table)
        assert table.num_rows == 3
        assert result.to_arrow().num_rows == table.num_rows

        # fetchone
        assert QueryResult(engine.connection, "SELECT COUNT(*) FROM feature").fetchone()[0] == 3

        # fetchall
        rows = QueryResult(engine.connection, "SELECT sequence FROM feature ORDER BY sequence").fetchall()
        assert len(rows) == 3
        result = QueryResult(engine.connection, "SELECT sequence FROM feature ORDER BY sequence")
        assert result.fetchone() == rows[0]
        assert result.fetchall() == rows[1:]

        # iter
        assert len(list(QueryResult(engine.connection, "SELECT sequence FROM feature"))) == 3

        # statements run once
        QueryResult(engine.connection, "CREATE TABLE t AS SELECT 1 AS x").fetchall()
        QueryResult(engine.connection, "INSERT INTO t VALUES (2)").to_df()
        assert QueryResult(engine.connection, "SELECT COUNT(*) FROM t").fetchone()[0] == 2

        # a partly read result does not block later reads
        partial = QueryResult(engine.connection, "SELECT sequence FROM feature")
        partial.fetchone()
        assert QueryResult(engine.connection, "SELECT sequence FROM feature").to_arrow().num_rows == 3
        assert len(partial.fetchall()) == 2

        # rows stream in batches, across other queries on the connection
        many = QueryResult(engine.connection, "SELECT range AS i FROM range(25000)")
        assert many.fetchone() == (0,)
        assert QueryResult(engine.connection, "SELECT COUNT(*) FROM feature").fetchone() == (3,)
        assert [row[0] for row in many] == list(range(1, 25000))

        # filter narrows the rows of a query
        charged = QueryResult(engine.connection, "SELECT sequence, charge FROM feature").filter("charge = 2")
        assert {row[1] for row in charged.fetchall()} == {2}
    finally:
        engine.close()


def test_fetchall_exact_reads_the_rows_once_as_fetchall_does():
    """A TIME_NS keeps its nanoseconds as text; the rows are read once, those left after fetchone() are fetchall()'s,
    and rows that failed to come are still there."""
    connection = duckdb.connect()
    sql = "SELECT i, TIME_NS '01:02:03.123456789' AS t FROM range(2) r(i)"
    result = QueryResult(connection, sql)
    assert result.fetchall_exact() == [(0, "01:02:03.123456789"), (1, "01:02:03.123456789")]
    assert (result.fetchall_exact(), result.fetchall(), result.fetchone()) == ([], [], None)
    partial = QueryResult(connection, sql)
    assert partial.fetchone()[0] == 0
    assert [i for i, _ in partial.fetchall_exact()] == [1]
    assert partial.fetchall_exact() == []
    # Rows that failed to come are not read.
    connection.sql("CREATE TABLE t AS SELECT 'bad' AS v")
    failed = QueryResult(connection, "SELECT v::INTEGER AS v, TIME_NS '00:00:00.000000001' AS t FROM t")
    with pytest.raises(duckdb.ConversionException):
        failed.fetchall_exact()
    connection.sql("UPDATE t SET v = '42'")
    assert failed.fetchall_exact() == [(42, "00:00:00.000000001")]


def test_parquet_io(feature_parquet, dataset_parquet):
    """Parquet I/O: read_metadata, read_schema, row_count."""
    meta = read_parquet_metadata(feature_parquet)
    assert isinstance(meta, dict)
    assert meta["file_type"] == "feature_file"
    assert "qpx_version" in meta
    assert "creator" in meta
    assert "uuid" in meta
    assert len(meta["uuid"]) > 0

    schema = read_parquet_schema(feature_parquet)
    assert isinstance(schema, pa.Schema)
    assert "sequence" in schema.names

    assert parquet_row_count(feature_parquet) == 3
    assert parquet_row_count(dataset_parquet) == 1
