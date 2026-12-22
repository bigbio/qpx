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

        A fixed-size array is written as a list, HUGEINT, UHUGEINT and BIGNUM as DECIMAL(38, 0): a value of more
        digits fails DuckDB's cast, and BIT as its text of 0s and 1s. An INTERVAL column is a duration of 30-day
        months and a UNION column of one member that member, as a DataFrame gives them. A TIME WITH TIME ZONE,
        whose offset Arrow drops, a UNION of several members, an INTERVAL or UNION inside a list, array, map or
        struct, and a column that holds a struct of unnamed fields, which ROW() gives on DuckDB 1.5, and a type
        written otherwise raise ValueError: cast them.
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
        past 1,000 elements and floats to 8 digits. A HUGEINT, UHUGEINT, DECIMAL, BIGNUM, TIME_NS, BIT or TIME WITH
        TIME ZONE, and a list or array of them, is written as DuckDB's text of it: a DataFrame holds a HUGEINT or
        DECIMAL as a float, which keeps 15 to 17 digits, a TIME_NS to the microsecond and a BIT as its bytes, and
        refuses the others. A TIME_NS or TIMESTAMP_NS in a struct, map or union, which a DataFrame holds to the
        microsecond there, is its text too, as is a BIGNUM map key, which it refuses. A column that holds a struct of
        unnamed fields, which ROW() gives on DuckDB 1.5 and no SQL type names, stays as it is, as does a union of
        several members in a map key, whose text may equal another key's.
        """
        import numpy as np

        df = pd.DataFrame()
        if self._relation is not None:
            relation = self._cast(_csv_cast)
            df = (self._relation if relation is None else relation).df()
        with np.printoptions(threshold=sys.maxsize, floatmode="unique"):
            df.to_csv(path_or_buf, index=False, sep=sep)
        return len(df)

    def fetchall_exact(self) -> list[tuple]:
        """Fetch all rows as fetchall() does, a TIME_NS or TIMESTAMP_NS as DuckDB's text of it, where Python's time and
        datetime keep microseconds, and a BIGNUM map key, which DuckDB gives Python as no key, as its text too.

        A column that holds a struct of unnamed fields, which ROW() gives on DuckDB 1.5 and no SQL type names, stays
        as it is, as does a union of several members in a map key, whose text may equal another key's. Rows left
        after fetchone() or an iteration are those fetchall() gives.
        """
        relation = None
        if self._rows is None and self._relation is not None:
            relation = self._cast(lambda kind: _exact_in_python(kind, nested=True))
        if relation is None:
            return self.fetchall()
        rows = relation.fetchall()
        self._rows = iter([])
        return rows

    def _cast(self, cast_of):
        """The relation with each column cast to the type *cast_of* gives for its type, or None when it gives none."""
        casts = [cast_of(kind) for kind in self._relation.types]
        if not any(casts):
            return None
        columns = []
        for index, (name, cast) in enumerate(zip(unique_names(self._relation.columns), casts)):
            expression = f"CAST(#{index + 1} AS {cast})" if cast else f"#{index + 1}"
            columns.append(f"{expression} AS {_quoted(name)}")
        return self._relation.project(", ".join(columns))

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


# Types a DataFrame rounds, refuses or misreads where numpy holds them: at the top level and in a list or array.
_NUMPY_TEXT = ("hugeint", "uhugeint", "decimal", "bignum", "time_ns", "bit", "time with time zone")
# Types Python holds to the microsecond, as a DataFrame holds the values of a struct, map or union.
_NANOSECONDS = ("time_ns", "timestamp_ns")


def _csv_cast(kind) -> str | None:
    """The type a column is cast to before it becomes a DataFrame for CSV, or None to keep it."""
    leaf = kind
    while leaf.id in ("list", "array"):
        leaf = leaf.children[0][1]
    if leaf.id in _NUMPY_TEXT:
        return "VARCHAR"
    return _exact_in_python(kind, nested=False)


def _exact_in_python(kind, nested: bool) -> str | None:
    """The type a column of type *kind* is cast to for its values to be exact in Python, or None to keep it."""
    return None if _unnamed(kind) else _exact_type(kind, nested)


def _exact_type(kind, nested: bool, in_key: bool = False) -> str | None:
    """*kind* with each TIME_NS and TIMESTAMP_NS as VARCHAR, at the top and in a list or array only when *nested*, or
    None when it needs no cast; in a map key, a BIGNUM, which DuckDB gives Python as no key, is VARCHAR too."""
    if (nested and kind.id in _NANOSECONDS) or (in_key and kind.id == "bignum"):
        return "VARCHAR"
    if kind.id in ("list", "array"):
        child = _exact_type(kind.children[0][1], nested, in_key)
        return child and child + (f"[{kind.children[1][1]}]" if kind.id == "array" else "[]")
    if kind.id == "map":
        (_, key), (_, value) = kind.children
        key_cast, value_cast = _exact_type(key, True, True), _exact_type(value, True, in_key)
        return (key_cast or value_cast) and f"MAP({key_cast or key}, {value_cast or value})"
    if kind.id in ("struct", "tuple", "union"):
        return _members_type(kind, in_key)
    return None


def _members_type(kind, in_key: bool) -> str | None:
    """The struct, tuple or union *kind* with its members as _exact_type() casts them, or None when it needs no cast. In
    a map key, a union of several members stays as it is: the text of two keys of different members may be the same,
    which makes them one key."""
    # A union's first child is its tag.
    members = kind.children[1:] if kind.id == "union" else kind.children
    if in_key and len(members) > 1 and kind.id == "union":
        return None
    casts = [_exact_type(child, True, in_key) for _, child in members]
    if not any(casts):
        return None
    return _row_type(kind, [(name, cast or str(child)) for (name, child), cast in zip(members, casts)])


def _unnamed(kind) -> bool:
    """Whether *kind* holds a struct of unnamed fields, which ROW() gives on DuckDB 1.5 and no SQL type names."""
    if kind.id in ("list", "array"):
        return _unnamed(kind.children[0][1])
    if kind.id not in ("map", "struct", "tuple", "union"):
        return False
    return any((kind.id == "struct" and not name) or _unnamed(child) for name, child in kind.children)


def _row_type(kind, members) -> str:
    """The struct, tuple or union type *kind* of *members*, pairs of a name and a type; a tuple's fields have no name."""
    if kind.id == "tuple":
        return "TUPLE(" + ", ".join(member for _, member in members) + ")"
    return f"{kind.id.upper()}(" + ", ".join(f"{_quoted(name)} {member}" for name, member in members) + ")"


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
    if not changed:
        return expression, False
    if _unnamed(kind):
        raise ValueError(f"Parquet output cannot hold the {kind} of column {column}; cast it, as to VARCHAR")
    # DuckDB casts a BIGNUM to a DECIMAL through its text only.
    text, _ = _parquet_type(column, kind, bignum="VARCHAR")
    if text != cast:
        expression = f"CAST({expression} AS {text})"
    return f"CAST({expression} AS {cast})", False


def _parquet_type(column: str, kind, bignum: str = "DECIMAL(38, 0)") -> tuple[str, bool]:
    """The DuckDB type that Parquet output casts a value of type *kind* to, a BIGNUM to *bignum*, and whether it
    differs from *kind*."""
    if kind.id in ("hugeint", "uhugeint", "bignum", "bit"):
        # Arrow takes a HUGEINT or UHUGEINT as a 128-bit decimal, where a UHUGEINT above 2**127 comes back negative,
        # and a BIGNUM or BIT as binary, DuckDB's own encoding of it.
        return {"bignum": bignum, "bit": "VARCHAR"}.get(kind.id, "DECIMAL(38, 0)"), True
    if kind.id in ("time with time zone", "interval", "union"):
        raise ValueError(f"Parquet output cannot hold the {kind} of column {column}; cast it, as to VARCHAR")
    if kind.id not in ("list", "array", "map", "struct", "tuple"):
        return str(kind), False
    # An array's children are its element type and its size.
    children = [
        (name, _parquet_type(column, child, bignum)) for name, child in kind.children[: 1 if kind.id == "array" else None]
    ]
    changed = kind.id == "array" or any(child_changed for _, (_, child_changed) in children)
    if kind.id in ("list", "array"):
        return f"{children[0][1][0]}[]", changed
    if kind.id == "map":
        return f"MAP({children[0][1][0]}, {children[1][1][0]})", changed
    return _row_type(kind, [(name, cast) for name, (cast, _) in children]), changed
