"""BaseStructure — lazy DuckDB-backed data structure over a Parquet file."""

from __future__ import annotations

from pathlib import Path
from typing import Iterator

import pyarrow as pa
import pyarrow.parquet as pq

from qpx.core.convert import QueryResult
from qpx.core.data.footer_validation import (
    duplicate_composite_issues,
    footer_issues,
    mixed_identity_issues,
    stale_identity_issues,
    undeclared_column_issues,
)
from qpx.core.data.label_validation import label_vocabulary_issues
from qpx.core.data.schema import _SCAN_FORMAT_VIEWS, ValidationResult, pg_quantity_issues, pg_referential_issues_from_query
from qpx.core.engine import DuckDBEngine, create_engine
from qpx.core.lazy_pandas import pd
from qpx.core.parquet_io import local_parquet_files, read_parquet_metadata
from qpx.core.query import LazyQuery, _escape_sql_string
from qpx.core.sql import sql_build, validate_identifier

# Rows per Arrow batch while validating: bounds the memory a validation holds.
_VALIDATE_BATCH_ROWS = 100_000


class BaseStructure:
    """
    Lazy DuckDB-backed data structure over a Parquet file.

    Thin wrapper on core.query.LazyQuery — domain-specific methods only.
    All query building, materialization, and I/O lives in qpx.core.
    """

    _schema_class = None  # Override in subclasses (e.g., FeatureSchema)

    def __init__(
        self,
        engine: DuckDBEngine,
        table_name: str,
        file_path: Path,
        file_paths=None,
        query: LazyQuery | None = None,
    ):
        self._engine = engine
        self._table_name = table_name
        self._file_path = file_path
        # Every file backing this structure. A sharded structure has more than
        # one, and ``_file_path`` names only the first (kept for provenance), so
        # anything that re-registers the data from a path MUST use this list or
        # it silently reads a subset (bigbio/qpx#286). Defaults to the single
        # file so producers that pass only ``file_path`` stay correct.
        # Keep locators exactly as given. Path() would rewrite an "s3://bucket/x"
        # URI to "s3:/bucket/x" and it would no longer resolve.
        self._file_paths = list(file_paths) if file_paths else [file_path]
        self._query = query if query is not None else LazyQuery(engine, table_name)

    @property
    def file_paths(self) -> list:
        """Every file backing this structure, in registration order.

        A sharded structure has more than one; ``_file_path`` names only the
        first. Anything re-registering the data from a path must use this, or it
        silently reads a subset (bigbio/qpx#286).
        """
        return list(self._file_paths)

    @classmethod
    def from_file(cls, path: str | Path, **engine_kwargs) -> BaseStructure:
        """Open a standalone Parquet file (creates its own DuckDB engine)."""
        path = Path(path)
        engine = create_engine(**engine_kwargs)
        table_name = cls._schema_class.view_name
        engine.register_parquet(table_name, path)
        return cls(engine=engine, table_name=table_name, file_path=path)

    # --- Schema ---
    @classmethod
    def schema(cls) -> pa.Schema:
        return cls._schema_class.get_arrow_schema()

    @classmethod
    def view_name(cls) -> str:
        """The QPX view the structure reads, such as ``feature``."""
        return cls._schema_class.view_name

    @classmethod
    def primary_key(cls) -> tuple[str, ...]:
        """The columns of the view's primary key, such as ``("feature_id",)``."""
        return cls._schema_class.primary_key

    @property
    def engine(self) -> DuckDBEngine:
        """The engine the structure's queries run on: that of its dataset."""
        return self._engine

    # --- Lazy query building (delegates to core.query.LazyQuery) ---
    def select(self, *columns: str) -> BaseStructure:
        return self._with_query(self._query.select(*columns))

    def filter(self, condition: str) -> BaseStructure:
        return self._with_query(self._query.filter(condition))

    def limit(self, n: int) -> BaseStructure:
        return self._with_query(self._query.limit(n))

    def join(self, other: BaseStructure, on: str | None = None) -> BaseStructure:
        """Join on the column *on*; without it, on the primary key of one of the two that the other names."""
        self._require_same_engine(other)
        if on is None:
            on = self._auto_join_key(other)
            if not (self.has_column(on) and other.has_column(on)):
                # A file may leave out an optional key, such as psm.feature_id: then no row names one of the other.
                return self._join_where(other, "false")
        return self._with_query(self._query.join(other.query, on=on))

    def _join_where(self, other: BaseStructure, condition: str) -> BaseStructure:
        """Join on *condition*, which names this structure's rows ``a`` and *other*'s ``b``."""
        self._require_same_engine(other)
        return self._with_query(self._query.join_where(other.query, condition))

    def _require_same_engine(self, other: BaseStructure) -> None:
        """A join runs on this structure's connection, which only knows the views of its own dataset."""
        if other.engine is not self._engine:
            raise ValueError("Both structures of a join must come from one dataset; query several with a DatasetCollection")

    def _join_list_membership(
        self,
        other: BaseStructure,
        list_column: str,
        value_column: str,
    ) -> BaseStructure:
        """Join by expanding one of this structure's list columns."""
        self._require_same_engine(other)
        return self._with_query(
            self._query.join_list_membership(
                other.query,
                list_column=list_column,
                value_column=value_column,
            )
        )

    def has_column(self, name: str) -> bool:
        """Whether the view has the column *name*: a file may leave out an optional one."""
        return name in self._engine.view_columns(self._table_name)

    def _column_or_null(self, name: str) -> str:
        """*name*, or NULL when the view lacks it: an optional column a file may leave out."""
        return name if self.has_column(name) else "NULL"

    def order_by(self, *columns: str, desc: bool = False) -> BaseStructure:
        return self._with_query(self._query.order_by(*columns, desc=desc))

    # --- Materialization (delegates to core.convert.QueryResult) ---
    def to_df(self, dtype_backend: str | None = None) -> pd.DataFrame:
        """Execute query and return pandas DataFrame; ``dtype_backend="pyarrow"`` keeps nested columns in Arrow memory."""
        return QueryResult(self._engine.connection, self._query.build_sql()).to_df(dtype_backend)

    def to_arrow(self) -> pa.Table:
        """Execute query and return Arrow Table."""
        return self._engine.connection.sql(self._query.build_sql()).to_arrow_table()

    def to_polars(self):
        """Execute query and return Polars DataFrame."""
        return QueryResult(self._engine.connection, self._query.build_sql()).to_polars()

    def count(self) -> int:
        return self._query.count()

    @property
    def query(self) -> LazyQuery:
        """Return the immutable query backing this structure."""
        return self._query

    # --- Batch iteration (for sample-level processing) ---
    def iter_batches(self, partition_by: str, batch_size: int = 20) -> Iterator[tuple[list, pd.DataFrame]]:
        """
        Iterate over data in batches, partitioned by a column.

        Yields (partition_values, DataFrame) tuples; None stands for the rows
        without a value. Useful for memory-bounded processing of large datasets.
        """
        all_values = self._query.distinct_values(partition_by)
        for i in range(0, len(all_values), batch_size):
            batch_values = all_values[i : i + batch_size]
            placeholders = ", ".join(f"'{_escape_sql_string(str(v))}'" for v in batch_values if v is not None) or "NULL"
            condition = f"{partition_by} IN ({placeholders})"
            if None in batch_values:
                condition = f"({condition} OR {partition_by} IS NULL)"
            filtered = self._query.filter(condition)
            df = QueryResult(self._engine.connection, filtered.build_sql()).to_df()
            yield batch_values, df

    # --- Validation ---
    def validate(self, *, strict: bool = False, semantic: bool = False, check_identity: bool = False) -> ValidationResult:
        """Validate this structure's data against its schema.

        ``strict=True`` (used by ``qpxc validate``) promotes duplicate-PK and
        required-null issues to errors; the default is lenient. Rows are read in
        batches; only the primary-key columns are held for the whole view.
        ``semantic=True`` also checks PSM and feature peptidoforms, modification
        positions and m/z values. ``check_identity=True`` also re-derives each id
        from the declared composite.
        """
        view = self._schema_class
        severity = "error" if strict else "warning"
        query = self._query.build_sql()
        schema = self._engine.connection.sql(sql_build("SELECT * FROM ($query) LIMIT 0", query=query)).to_arrow_table().schema
        # DuckDB drops footer metadata, so the footers are read from the local files.
        footers = [(str(path), pq.read_metadata(path).metadata or {}) for path in local_parquet_files(self._file_paths)]
        # A single PSM or PrSM file has one format; never apply the first shard's
        # declaration to a union of several files.
        if view.view_name in _SCAN_FORMAT_VIEWS and len(footers) == 1:
            scan_format = footers[0][1].get(b"scan_format")
            if scan_format:
                schema = schema.with_metadata({**(schema.metadata or {}), b"scan_format": scan_format})
        # Whole-view queries run before the batches stream: a new query on the
        # connection would end the stream.
        keys = None
        key_columns = view.key_columns(schema.names)
        if key_columns:
            columns = ", ".join(validate_identifier(name) for name in key_columns)
            keys = self._engine.connection.sql(
                sql_build("SELECT $columns FROM ($query)", columns=columns, query=query)
            ).to_arrow_table()
        referential = footer_issues(view, footers, severity) + undeclared_column_issues(view, schema.names)
        referential += label_vocabulary_issues(self._engine, query, view.view_name, schema)
        if view.identity_composite is not None:
            referential += mixed_identity_issues(view, footers)
        if check_identity:
            referential += stale_identity_issues(self._engine, query, view, schema.names, footers, severity)
        referential += duplicate_composite_issues(self._engine, query, view, schema.names, footers, severity)
        if view.view_name == "pg":
            referential += self._pg_view_issues(query, set(schema.names), severity)
        if view.view_name in ("prsm", "proteoform_composition"):
            from qpx.core.dataset_validation import top_down_shape_issues

            referential += top_down_shape_issues(self._engine, query, view.view_name, set(schema.names), severity)
        # Only the columns the row checks read are streamed; the constant keeps the
        # select valid for a view that has none of them.
        columns = ", ".join(["1 AS _validation_row", *map(validate_identifier, view.validation_columns(schema))])
        batches = self._engine.connection.sql(
            sql_build("SELECT $columns FROM ($query)", columns=columns, query=query)
        ).to_arrow_reader(_VALIDATE_BATCH_ROWS)
        result = view.validate_batches(schema, batches, keys, referential, strict=strict)
        # A mistyped column is already reported, and the semantic queries cannot bind to it
        if semantic and not any(issue.check == "type_mismatch" for issue in result.issues):
            from qpx.core.semantic_validation import semantic_issues

            result.issues.extend(semantic_issues(self._engine, query, schema.names, view.view_name, severity))
        return result

    def _pg_view_issues(self, query: str, names: set[str], severity: str) -> list:
        """Whole-view pg checks: referential invariants and the presence of a quantity."""
        issues = []
        if {"pg_accessions", "grouped_runs", "label"} <= names:
            issues += pg_referential_issues_from_query(self._engine, query, "pg", severity)
        if {"label", "intensity"} <= names:
            issues += pg_quantity_issues(self._engine, query, "pg")
        return issues

    # --- Parquet metadata (delegates to core.parquet_io) ---
    @property
    def file_metadata(self) -> dict[str, str]:
        # A Hive-partitioned view is a directory: its files carry the footer of the writer that wrote them.
        files = local_parquet_files([self._file_path])
        return read_parquet_metadata(files[0] if files else self._file_path)

    # --- Internals ---
    def _with_query(self, new_query: LazyQuery) -> BaseStructure:
        """Return a clone with a different LazyQuery (immutable pattern)."""
        return self.__class__(
            engine=self._engine,
            table_name=self._table_name,
            file_path=self._file_path,
            file_paths=self.file_paths,
            query=new_query,
        )

    def _auto_join_key(self, other: BaseStructure) -> str:
        """The primary key of one of the two that the other names, such as psm.feature_id or run_file_name of run.

        Each row then meets one row of that view: a value both merely share, such as the run of a psm
        and a feature, would match every pair of the run.
        """
        common = set(self.schema().names) & set(other.schema().names)
        for structure in (other, self):
            key = structure.primary_key()
            if len(key) == 1 and key[0] in common:
                return key[0]
        raise ValueError(f"{self.view_name()} has no key to join {other.view_name()} on; name the column with on=")

    def __repr__(self):
        return f"{self.__class__.__name__}('{self._file_path}', rows={self.count()})"

    def __len__(self):
        return self.count()
