"""DuckDB connection management, configuration, and resource settings."""

from __future__ import annotations

import contextlib
import logging
import os
import re
import tempfile
import threading
from pathlib import Path

import duckdb

from qpx.core.parquet_io import partition_glob
from qpx.core.query import _escape_sql_string
from qpx.core.sql import escape_path, sql_build, validate_identifier, validate_table
from qpx.core.struct_lists import STRUCT_LIST_COLUMNS, field_nulls, footer_layouts, is_struct, layout_groups, restore_items

logger = logging.getLogger(__name__)

_SAFE_SET_VALUE = re.compile(r"^[\w./:@\-]+$")

# The characters that make DuckDB read a path as a glob.
_GLOB_CHARACTERS = re.compile(r"[*?\[]")

# Columns that became list<int32> after files were written. Older files are read
# in the current shape: mz.scan was a single int32 before it followed the
# PSM/feature scan convention.
_SCALAR_TO_LIST_COLUMNS: dict[str, tuple[str, ...]] = {"mz": ("scan",)}


def _validate_set_value(value: str, name: str) -> str:
    """Validate a value used in a DuckDB SET statement."""
    if not _SAFE_SET_VALUE.match(value):
        raise ValueError(f"Invalid character in DuckDB config '{name}': {value!r}")
    return value


# Resource settings of the running command (see duckdb_defaults), used by every
# connection that does not set its own.
_command_resources: dict[str, str | int | Path | None] = {}

# The in-memory database of each open duckdb_defaults block, innermost last, opened by scratch_connection.
_block_databases: list[duckdb.DuckDBPyConnection | None] = []
_block_databases_lock = threading.Lock()

# DuckDB's spill folder of an in-memory database, in the working directory.
SPILL_FOLDER = ".tmp"


# The units DuckDB shows a memory setting in.
# The units DuckDB shows a memory limit in.
_MEMORY_UNITS = {"bytes": 1, "KiB": 1 << 10, "MiB": 1 << 20, "GiB": 1 << 30, "TiB": 1 << 40, "PiB": 1 << 50}

# A memory limit of a number and a unit DuckDB reads, such as 16GB, and the units in lowercase.
_MEMORY_LIMIT = re.compile(r"(\d+(?:\.\d+)?)([a-z]+)", re.IGNORECASE)
_MEMORY_LIMIT_UNITS = {
    **dict.fromkeys(("b", "byte", "bytes"), 1),
    **dict.fromkeys(("k", "kb", "kilobyte", "kilobytes"), 10**3),
    **dict.fromkeys(("m", "mb", "megabyte", "megabytes"), 10**6),
    **dict.fromkeys(("g", "gb", "gigabyte", "gigabytes"), 10**9),
    **dict.fromkeys(("t", "tb", "terabyte", "terabytes"), 10**12),
    "kib": 1 << 10,
    "mib": 1 << 20,
    "gib": 1 << 30,
    "tib": 1 << 40,
}


def _threadless_database() -> duckdb.DuckDBPyConnection:
    """An in-memory database that runs its queries on the calling thread and starts no other."""
    try:
        return duckdb.connect(":memory:", config={"threads": 1, "async_threads": 0})
    except duckdb.InvalidInputException:
        # DuckDB before 2.0 has no async threads.
        return duckdb.connect(":memory:", config={"threads": 1})


def memory_limit_bytes(memory_limit: str) -> int:
    """The bytes of a DuckDB memory limit such as ``16GB``, as DuckDB reads it.

    DuckDB shows a limit to a tenth of a unit, rounded down (1488MB as 1.3 GiB), so the bytes
    of a number and a unit are read from the text; those of another limit DuckDB reads, such
    as 1e9B, from what DuckDB shows. The database that reads it starts no thread, as each would
    keep a malloc arena of its own before a command's estimate (see
    qpx.core.memory.defer_arena_limit).
    """
    with _threadless_database() as conn:
        conn.execute(sql_build("SET memory_limit='$val'", val=_validate_set_value(memory_limit, "memory_limit")))
        value, unit = conn.execute("SELECT current_setting('memory_limit')").fetchone()[0].split()
    match = _MEMORY_LIMIT.fullmatch(memory_limit)
    if match and match[2].lower() in _MEMORY_LIMIT_UNITS:
        return int(float(match[1]) * _MEMORY_LIMIT_UNITS[match[2].lower()])
    return int(float(value) * _MEMORY_UNITS[unit])


def set_command_resources(memory_limit: str, threads: int) -> None:
    """Give the connections the running :func:`duckdb_defaults` block opens from here on *memory_limit* and *threads*."""
    _command_resources.update(memory_limit=memory_limit, threads=threads)


@contextlib.contextmanager
def duckdb_defaults(
    memory_limit: str | None = None,
    threads: int | None = None,
    temp_directory: str | Path | None = None,
):
    """Apply these resource settings to the DuckDB connections opened inside the block that do not set their own.

    The settings are process-wide for the duration of the block, so they also reach
    connections that a command opens in helpers and post-processing steps.

    DuckDB creates the spill folder on the first spill; DuckDB 2.0 removes it only when
    the connection that created it closes last, so connections sharing it can leave it
    empty behind. A folder the block created is removed at its end once it is empty.
    The database of the block's short queries (see scratch_connection) closes first.
    """
    spill = Path(temp_directory or SPILL_FOLDER)
    spill_existed = spill.exists()
    previous = dict(_command_resources)
    _command_resources.update(memory_limit=memory_limit, threads=threads, temp_directory=temp_directory)
    _block_databases.append(None)
    try:
        yield
    finally:
        with _block_databases_lock:
            database = _block_databases.pop()
        if database is not None:
            database.close()
        _command_resources.clear()
        _command_resources.update(previous)
        if not spill_existed:
            # Spill files of a connection still open keep the folder.
            with contextlib.suppress(OSError):
                spill.rmdir()


class TempFile:
    """A new empty file in a connection's ``temp_directory``, for a copy of an input.

    DuckDB removes only a spill folder it created itself, so :meth:`remove` also removes
    the folder once it is empty if :meth:`create` created it. Remove the file after closing the
    connections that spill there: one that spilled fails its next spill once the folder is gone.
    """

    def __init__(self, path: str, created_folder: str | None):
        self.path = path
        self._created_folder = created_folder

    @classmethod
    def create(cls, conn: duckdb.DuckDBPyConnection, prefix: str, suffix: str) -> TempFile:
        """Create the file in *conn*'s ``temp_directory``, and the folder if it is missing."""
        folder = os.path.abspath(conn.execute("SELECT current_setting('temp_directory')").fetchone()[0])
        created_folder = None
        while True:
            try:
                handle, path = tempfile.mkstemp(prefix=prefix, suffix=suffix, dir=folder)
                break
            except FileNotFoundError:
                if os.path.islink(folder):
                    raise  # it links to a missing folder, which making the folder cannot fix
                # Missing, or removed since by another process that had made it and emptied it;
                # another process may also make it again first.
                with contextlib.suppress(FileExistsError):
                    os.makedirs(folder)
                created_folder = folder
        os.close(handle)
        return cls(path, created_folder)

    def remove(self) -> None:
        """Remove the file, and the folder if this created it and nothing else is left in it."""
        os.remove(self.path)
        if self._created_folder:
            # Spill files of a connection still open keep the folder.
            with contextlib.suppress(OSError):
                os.rmdir(self._created_folder)


def _set_resources(
    conn: duckdb.DuckDBPyConnection,
    memory_limit: str | None,
    threads: int | None,
    temp_directory: str | Path | None = None,
) -> None:
    """Apply the given memory limit, thread count and spill directory; ``None`` keeps the command's or DuckDB's default.

    DuckDB defaults to 80% of RAM and one thread per CPU, both capped by a cgroup
    limit such as a container's CPU or memory quota, and spills an in-memory
    database to ``.tmp`` in the working directory.
    """
    memory_limit = memory_limit or _command_resources.get("memory_limit")
    threads = threads or _command_resources.get("threads")
    temp_directory = temp_directory or _command_resources.get("temp_directory")
    if temp_directory:
        conn.execute(sql_build("SET temp_directory='$path'", path=_escape_sql_string(str(temp_directory))))
    if memory_limit is not None:
        conn.execute(
            sql_build(
                "SET memory_limit='$val'",
                val=_validate_set_value(memory_limit, "memory_limit"),
            )
        )
    if threads is None and hasattr(os, "sched_getaffinity"):
        # DuckDB counts every CPU of the host and ignores the affinity mask that
        # taskset or a SLURM/LSF cpuset sets, so it would oversubscribe those CPUs.
        default = conn.execute("SELECT current_setting('threads')").fetchall()[0][0]
        threads = min(default, len(os.sched_getaffinity(0)))
    if threads is not None:
        conn.execute(sql_build("SET threads=$val", val=str(int(threads))))


class DuckDBEngine:
    """
    Manages a DuckDB connection with configurable resources.

    Used by Dataset (shared connection) and standalone structures
    (own connection). All DuckDB tuning lives here.
    """

    def __init__(
        self,
        memory_limit: str | None = None,
        threads: int | None = None,
        temp_directory: str | None = None,
        s3_config: dict | None = None,
    ):
        self._conn = create_connection(memory_limit, threads, temp_directory)
        self._conn.execute("SET enable_progress_bar=true")
        if s3_config is not None:
            self._setup_s3(s3_config)

    def _setup_s3(self, config: dict) -> None:
        """Configure DuckDB httpfs for S3 access.

        The settings are GLOBAL so that cursors of the connection, which stream
        query rows, read S3 too; the in-memory database is this engine's own.
        """
        self._conn.execute("INSTALL httpfs")
        self._conn.execute("LOAD httpfs")
        if "region" in config:
            self._conn.execute(
                sql_build(
                    "SET GLOBAL s3_region='$val'",
                    val=_validate_set_value(config["region"], "s3_region"),
                )
            )
        if "access_key_id" in config and "secret_access_key" in config:
            self._conn.execute(
                sql_build(
                    "SET GLOBAL s3_access_key_id='$val'",
                    val=_validate_set_value(config["access_key_id"], "s3_access_key_id"),
                )
            )
            self._conn.execute(
                sql_build(
                    "SET GLOBAL s3_secret_access_key='$val'",
                    val=_validate_set_value(config["secret_access_key"], "s3_secret_access_key"),
                )
            )
        if "endpoint" in config:
            self._conn.execute(
                sql_build(
                    "SET GLOBAL s3_endpoint='$val'",
                    val=_validate_set_value(config["endpoint"], "s3_endpoint"),
                )
            )
        if "use_ssl" in config:
            # False for a service served over plain HTTP, such as a local MinIO.
            self._conn.execute("SET GLOBAL s3_use_ssl=true" if config["use_ssl"] else "SET GLOBAL s3_use_ssl=false")
        if config.get("anonymous", False):
            self._conn.execute("SET GLOBAL s3_url_style='path'")
        if "url_style" in config:
            self._conn.execute(
                sql_build(
                    "SET GLOBAL s3_url_style='$val'",
                    val=_validate_set_value(config["url_style"], "s3_url_style"),
                )
            )

    @property
    def connection(self) -> duckdb.DuckDBPyConnection:
        return self._conn

    def _column_types(self, relation: str) -> dict[str, str]:
        """The DuckDB type of each column of *relation* (a view or a query)."""
        describe = sql_build("SELECT column_name, column_type FROM (DESCRIBE $relation)", relation=relation)
        return dict(self._conn.execute(describe).fetchall())

    @staticmethod
    def _select(view: str, source: str, types: dict[str, str], layouts: dict[str, list[dict]], nulls: dict) -> str:
        """The rows of *source*, with legacy scalar columns and the struct lists of *layouts* read as lists.

        *nulls* is :func:`field_nulls` of the files of *source*.
        """
        legacy = [
            column for column in _SCALAR_TO_LIST_COLUMNS.get(view, ()) if column in types and not types[column].endswith("]")
        ]
        replace = [
            sql_build("CASE WHEN $column IS NULL THEN NULL ELSE [CAST($column AS INTEGER)] END AS $column", column=column)
            for column in map(validate_identifier, legacy)
        ] + restore_items(layouts, types, nulls)
        if not replace:
            return sql_build("SELECT * FROM $source", source=source)
        return sql_build("SELECT * REPLACE ($replace) FROM $source", replace=", ".join(replace), source=source)

    def _create_view(self, name: str, files: str, options: str = "", one_file: bool = False) -> None:
        """Create view *name* over the Parquet *files* (SQL), reading legacy scalar columns and struct lists as lists.

        Files that one ``read_parquet`` cannot read as each file alone, such as
        files whose footers declare different struct-list layouts, are read group
        by group (see :func:`layout_groups`) and unioned by name. The footer of a
        single file is read only once it holds a struct. If the view cannot be
        restored it is dropped, so that no query reads the files unrestored.
        """
        view = validate_table(name)
        source = sql_build("read_parquet($files$options)", files=files, options=options)
        plain = sql_build("SELECT * FROM $source", source=source)
        self._conn.execute(sql_build("CREATE OR REPLACE VIEW $view AS $query", view=view, query=plain))
        try:
            query = self._restored(view, files, source, options, one_file)
            if query != plain:
                self._conn.execute(sql_build("CREATE OR REPLACE VIEW $view AS $query", view=view, query=query))
        except Exception:
            self._conn.execute(sql_build("DROP VIEW IF EXISTS $view", view=view))
            raise

    def _nulls(self, files: str, layouts: dict[str, list[dict]]) -> dict[str, dict[str, str]]:
        """:func:`field_nulls` of the Parquet *files* (SQL), read only if they declare struct-list *layouts*."""
        return field_nulls(self._conn, files) if layouts else {}

    def _restored(self, view: str, files: str, source: str, options: str, one_file: bool) -> str:
        """The query of *view*, registered over *source*, that reads its legacy scalar columns and struct lists as lists."""
        types = self._column_types(view)
        if one_file:
            # One file is one group; only its declared layouts are needed, and only once it holds a struct.
            structs = any(is_struct(types.get(column, "")) for column in STRUCT_LIST_COLUMNS)
            groups = [([], next(iter(footer_layouts(self._conn, files).values()), {}) if structs else {})]
        elif any(column in types for column in STRUCT_LIST_COLUMNS):
            groups = layout_groups(self._conn, files)
        else:
            groups = [([], {})]
        if len(groups) == 1:
            return self._select(view, source, types, groups[0][1], self._nulls(files, groups[0][1]))
        selects = []
        for paths, layouts in groups:
            group = ", ".join(sql_build("'$path'", path=escape_path(path)) for path in paths)
            group_source = sql_build("read_parquet([$group]$options)", group=group, options=options)
            group_types = self._column_types(sql_build("SELECT * FROM $source", source=group_source))
            bare = [column for column in STRUCT_LIST_COLUMNS if is_struct(group_types.get(column, "")) and column not in layouts]
            if bare:
                raise ValueError(
                    f"{paths[0]} holds {', '.join(bare)} as a struct without a qpx.struct_lists layout, "
                    f"so it cannot be read with the other files of {view}"
                )
            selects.append(self._select(view, group_source, group_types, layouts, self._nulls(f"[{group}]", layouts)))
        return " UNION ALL BY NAME ".join(selects)

    def register_parquet(self, name: str, file_path: str | Path) -> None:
        """Register a Parquet file as a lazy DuckDB view."""
        self._create_view(name, sql_build("'$path'", path=escape_path(str(file_path))), one_file=True)

    def register_parquet_files(self, name: str, file_paths) -> None:
        """Register several Parquet shards as one unioned DuckDB view.

        DuckDB unions the files by column name, matching the S3 glob path so a
        multi-shard structure yields the same rows locally and over S3
        (bigbio/qpx#252); a shard without a column reads as null for it.
        """
        paths = list(file_paths)
        if len(paths) == 1:
            self.register_parquet(name, paths[0])
            return
        path_list = ", ".join(f"'{escape_path(str(p))}'" for p in paths)
        self._create_view(name, f"[{path_list}]", ", union_by_name=true")

    def register_partitioned_parquet(self, name: str, directory: str | Path, files: list[str] | None = None) -> None:
        """Register a Hive-partitioned Parquet directory, or only some *files* of it, as a DuckDB view.

        A run name is a string however it looks: autocast, ``1/10`` would be a
        BIGINT and ``2024-01-15`` a DATE. The partitions are unioned by name, as
        shards are: read with the types of the first file, a value another file
        stores as ``DOUBLE`` would read as that file's ``FLOAT``.
        """
        paths = [escape_path(path) for path in files] if files else [_escape_sql_string(partition_glob(directory))]
        hive_types = ", hive_types={'run_file_name': 'VARCHAR'}" if next(Path(directory).rglob("run_file_name=*"), None) else ""
        self._create_view(
            name,
            "[" + ", ".join(f"'{path}'" for path in paths) + "]",
            ", hive_partitioning=true, union_by_name=true" + hive_types,
        )

    def register_s3_parquet(self, name: str, s3_path: str) -> None:
        """Register an S3 Parquet file, or the files of a glob, as a DuckDB view."""
        path = sql_build("'$path'", path=_escape_sql_string(s3_path))
        self._create_view(name, path, ", union_by_name=true", one_file=not _GLOB_CHARACTERS.search(s3_path))

    def register_view(self, name: str, sql: str) -> None:
        """Register ``sql`` as a named DuckDB view.

        ``name`` is validated as a table identifier before use. The view is created
        through ``execute`` rather than the relation API: DuckDB 2.0 refuses a
        relation while an earlier ``execute`` result on the connection is unread.
        """
        view = validate_table(name)
        self._conn.execute(sql_build("CREATE OR REPLACE VIEW $view AS $query", view=view, query=sql))

    def view_columns(self, view: str) -> set[str]:
        """Names of the columns of ``view``."""
        describe = sql_build("DESCRIBE $view", view=validate_table(view))
        return {row[0] for row in self._conn.execute(describe).fetchall()}

    def optional_columns(self, view: str, alias: str, names: tuple[str, ...]) -> str:
        """Select list for optional columns of ``view``: ``alias.name``, or ``NULL AS name`` when the view lacks it."""
        present = self.view_columns(view)
        return ", ".join(f"{alias}.{name}" if name in present else f"NULL AS {name}" for name in names)

    def execute(self, sql: str, params=None):
        """Run ``sql`` through the DB-API cursor.

        Read the result to the end: DuckDB 2.0 refuses relation work on the
        connection while an ``execute`` result is unread.
        """
        if params:
            return self._conn.execute(sql, params)
        return self._conn.execute(sql)

    def close(self):
        self._conn.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


def create_engine(**kwargs) -> DuckDBEngine:
    """Factory for creating a DuckDB engine with default settings."""
    return DuckDBEngine(**kwargs)


def create_connection(
    memory_limit: str | None = None,
    threads: int | None = None,
    temp_directory: str | Path | None = None,
) -> duckdb.DuckDBPyConnection:
    """Create an in-memory DuckDB connection with validated resource settings."""
    conn = duckdb.connect(":memory:")
    _set_resources(conn, memory_limit, threads, temp_directory)
    return conn


def scratch_connection() -> duckdb.DuckDBPyConnection:
    """A connection for a short query, such as a check of a written file, which the caller closes.

    Inside a ``duckdb_defaults`` block it is a cursor on one in-memory database that the block
    opens on first use and closes at its end: opening a database takes about 8 ms, a cursor
    0.1 ms. Other cursors see the tables and views it creates, so a query keeps its own in
    temporary ones (``register``, ``CREATE TEMP VIEW``). Outside a block it is a database of its own.
    """
    with _block_databases_lock:
        if _block_databases:
            if _block_databases[-1] is None:
                _block_databases[-1] = create_connection()
            return _block_databases[-1].cursor()
    return create_connection()


def create_converter_connection(
    memory_limit: str | None = None,
    threads: int | None = None,
    temp_directory: str | None = None,
) -> duckdb.DuckDBPyConnection:
    """Create a validated DuckDB in-memory connection for converter use.

    Unifies DuckDB configuration across converters. Uses the same validation
    as DuckDBEngine to prevent injection via SET values.
    """
    conn = create_connection(memory_limit, threads, temp_directory)
    conn.execute("SET enable_progress_bar=true")
    conn.execute("SET preserve_insertion_order=false")
    return conn


def release_freed_memory() -> None:
    """Return the memory DuckDB has freed, but still caches for reuse, to the operating system.

    DuckDB's allocator flushes its caches, those of every connection in the process, when a
    database closes; an empty one, which starts no thread, is opened and closed to do so. Like
    any database that closes, it also stops the allocator's background threads, which a
    connection may have started with allocator_background_threads.
    """
    _threadless_database().close()
