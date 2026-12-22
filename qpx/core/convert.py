"""QueryResult — thin wrapper over DuckDB query results for materialization."""

from __future__ import annotations

import sys

import pyarrow as pa

from qpx.core.lazy_pandas import pd

# Rows fetched per batch when a result is iterated.
_BATCH_ROWS = 10_000


class QueryResult:
    """Read pandas, Arrow and row output through one DuckDB relation."""

    def __init__(self, connection, sql: str):
        self._connection = connection
        self._sql = sql
        # sql() runs a statement that is not a query at once; DuckDB 1.5 then returns None.
        self._relation = connection.sql(sql)
        self._rows = None

    def filter(self, condition: str) -> "QueryResult":
        """Keep the rows matching a SQL *condition*; DuckDB pushes it into the scans of the query."""
        return QueryResult(self._connection, f"SELECT * FROM ({self._sql}) WHERE {condition}")

    def to_df(self, dtype_backend: str | None = None) -> pd.DataFrame:
        """Materialize as a pandas DataFrame.

        A nested column becomes Python objects by default, about 8 KB per TMT16
        row. ``dtype_backend="pyarrow"`` keeps columns in Arrow memory instead.
        """
        if self._relation is None:
            return pd.DataFrame()
        if dtype_backend == "pyarrow":
            return self._relation.to_arrow_table().to_pandas(types_mapper=pd.ArrowDtype)
        if dtype_backend is not None:
            raise ValueError(f"Unknown dtype_backend {dtype_backend!r}; use 'pyarrow'")
        return self._relation.df()

    def to_arrow(self) -> pa.Table:
        """Materialize as an Arrow Table."""
        if self._relation is None:
            return pa.table({})
        return self._relation.to_arrow_table()

    @property
    def columns(self) -> list[str]:
        """The result's column names, a repeated name as often as the query gives it."""
        return [] if self._relation is None else self._relation.columns

    def to_parquet(self, path, compression: str = "zstd") -> int:
        """Write as a Parquet file, repeated names numbered as in a DataFrame, and return the row count.

        A fixed-size array is written as a list, and HUGEINT and UHUGEINT as DECIMAL(38, 0): a value of more
        digits fails DuckDB's cast. An INTERVAL column is a duration of 30-day months and a UNION column of one
        member that member, as a DataFrame gives them. A TIME WITH TIME ZONE, whose offset Arrow drops, a UNION
        of several members, and an INTERVAL or UNION inside a list, array, map or struct raise ValueError: cast them.
        """
        import pyarrow.parquet as pq

        table = pa.table({})
        if self._relation is not None:
            names = unique_names(self._relation.columns)
            columns, durations = [], []
            for index, (name, kind) in enumerate(zip(names, self._relation.types)):
                expression, duration = _parquet_column(f"#{index + 1}", name, kind)
                columns.append(f"{expression} AS {_quoted(name)}")
                if duration:
                    durations.append(index)
            table = self._relation.project(", ".join(columns)).to_arrow_table()
            for index in durations:
                table = table.set_column(index, table.field(index).name, table.column(index).cast(pa.duration("us")))
        pq.write_table(table, str(path), compression=compression)
        return table.num_rows

    def to_csv(self, path_or_buf, sep: str = ",") -> int:
        """Write as CSV to a path or text buffer, as a DataFrame writes it, and return the row count.

        An array keeps every element and each float the digits that read back as it, where numpy shortens an array
        past 1,000 elements and floats to 8 digits. A HUGEINT, UHUGEINT or DECIMAL, and a list or array of them, is
        written as DuckDB's text of it: a DataFrame holds a HUGEINT or DECIMAL as a float, which keeps 15 to 17
        digits, and refuses a UHUGEINT.
        """
        import numpy as np

        df = pd.DataFrame()
        if self._relation is not None:
            kinds = self._relation.types
            if any(_holds_wide_number(kind) for kind in kinds):
                columns = []
                for index, (name, kind) in enumerate(zip(unique_names(self._relation.columns), kinds)):
                    expression = f"#{index + 1}"
                    if _holds_wide_number(kind):
                        expression = f"CAST({expression} AS VARCHAR)"
                    columns.append(f"{expression} AS {_quoted(name)}")
                df = self._relation.project(", ".join(columns)).df()
            else:
                df = self._relation.df()
        with np.printoptions(threshold=sys.maxsize, floatmode="unique"):
            df.to_csv(path_or_buf, index=False, sep=sep)
        return len(df)

    def to_polars(self):
        """Materialize as a Polars DataFrame."""
        import polars as pl

        return pl.from_arrow(self.to_arrow())

    def _row_iter(self):
        if self._rows is None:
            if self._relation is None:
                self._rows = iter([])
            elif self._relation.type == "QUERY_RELATION":
                self._rows = self._stream_rows()
            else:
                # A statement DuckDB has already run (DDL and DML on 2.0) holds its result.
                self._rows = iter(self._relation.fetchall())
        return self._rows

    def _stream_rows(self):
        # Rows stream in batches through a cursor of their own: reading part of them
        # neither loads the rest nor blocks the connection, on which DuckDB 2.0
        # refuses relation work while a result is unread. A cursor is a connection
        # of its own, so it does not see TEMP objects; fetchall() does.
        cursor = self._connection.cursor()
        try:
            cursor.execute(self._sql)
            while batch := cursor.fetchmany(_BATCH_ROWS):
                yield from batch
        finally:
            cursor.close()

    def fetchone(self):
        """Fetch a single row as a tuple."""
        return next(self._row_iter(), None)

    def fetchall(self):
        """Fetch all rows, or those left after fetchone() or an iteration, as a list of tuples.

        Unlike row iteration it reads on the connection itself, which sees its TEMP views and tables.
        """
        if self._rows is None and self._relation is not None and self._relation.type == "QUERY_RELATION":
            rows = self._relation.fetchall()
            self._rows = iter([])
            return rows
        return list(self._row_iter())

    def __iter__(self):
        """Iterate over rows."""
        return self._row_iter()


def unique_names(names):
    """Repeated column names numbered as in a DuckDB DataFrame: a, A_1, a_2; ASCII case does not tell names apart."""
    from string import ascii_lowercase, ascii_uppercase

    fold = str.maketrans(ascii_uppercase, ascii_lowercase)
    used, numbered = set(), []
    for name in names:
        unique, number = name, 0
        while unique.translate(fold) in used:
            number += 1
            unique = f"{name}_{number}"
        used.add(unique.translate(fold))
        numbered.append(unique)
    return numbered


def _quoted(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def _literal(text: str) -> str:
    return "'" + text.replace("'", "''") + "'"


def _holds_wide_number(kind) -> bool:
    """Whether a column is, or lists, numbers that numpy turns into floats: a struct or map holds them as Python values."""
    while kind.id in ("list", "array"):
        kind = kind.children[0][1]
    return kind.id in ("hugeint", "uhugeint", "decimal")


def _parquet_column(expression: str, column: str, kind) -> tuple[str, bool]:
    """The expression that gives a column of type *kind* as Parquet output writes it, and whether it holds the
    microseconds of an INTERVAL, which Arrow then takes as a duration."""
    if kind.id == "interval":
        # A month is 30 days, as in a DataFrame; Arrow's own interval has nanoseconds, which overflow past 292 years.
        return f"epoch_us({expression})", True
    if kind.id == "union":
        # The first child is the tag.
        members = kind.children[1:]
        if len(members) > 1:
            raise ValueError(f"Parquet output cannot hold the {kind} of column {column}; cast it, as to VARCHAR")
        name, member = members[0]
        return _parquet_column(f"union_extract({expression}, {_literal(name)})", column, member)
    cast, changed = _parquet_type(column, kind)
    return (f"CAST({expression} AS {cast})" if changed else expression), False


def _parquet_type(column: str, kind) -> tuple[str, bool]:
    """The DuckDB type that Parquet output casts a value of type *kind* to, and whether it differs from *kind*."""
    if kind.id in ("hugeint", "uhugeint"):
        # Arrow takes either as a 128-bit decimal: a UHUGEINT above 2**127 comes back negative.
        return "DECIMAL(38, 0)", True
    if kind.id in ("time with time zone", "interval", "union"):
        raise ValueError(f"Parquet output cannot hold the {kind} of column {column}; cast it, as to VARCHAR")
    if kind.id not in ("list", "array", "map", "struct"):
        return str(kind), False
    # An array's children are its element type and its size.
    children = [(name, _parquet_type(column, child)) for name, child in kind.children[: 1 if kind.id == "array" else None]]
    changed = kind.id == "array" or any(child_changed for _, (_, child_changed) in children)
    if kind.id in ("list", "array"):
        return f"{children[0][1][0]}[]", changed
    if kind.id == "map":
        return f"MAP({children[0][1][0]}, {children[1][1][0]})", changed
    return "STRUCT(" + ", ".join(f"{_quoted(name)} {cast}" for name, (cast, _) in children) + ")", changed
