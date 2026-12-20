"""
Query subcommands — run SQL, filter, and inspect QPX datasets.

These commands are fully functional because they only depend on
``qpx.Dataset`` and ``qpx.open_dataset()`` which are part of the core API.

Subcommands:
    qpxc query sql     — Run arbitrary SQL against a dataset
    qpxc query filter  — Filter a data structure by condition
    qpxc query head    — Show first N rows of a structure
"""

import logging
import sys
from pathlib import Path
from typing import Optional

import click

from qpx.cli.renamed import DATASET_PATH, RenamedCommand
from qpx.cli.resources import duckdb_resource_options
from qpx.dataset import Dataset

logger = logging.getLogger("qpx.cli.query")

# Shared option for the dataset path
_dataset_path_option = click.option(
    "--dataset",
    "dataset_path",
    help="Path to a QPX dataset directory",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)

# Valid QPX data structure names
# Derived from the canonical registry so a new structure cannot be supported
# by the library while the CLI silently rejects it (bigbio/qpx#289).
_VALID_STRUCTURES = Dataset.structure_names()


# ---------------------------------------------------------------------------
# Query group
# ---------------------------------------------------------------------------


@click.group("query")
def query_cmd():
    """Query and inspect QPX datasets."""
    pass


# ---------------------------------------------------------------------------
# SQL
# ---------------------------------------------------------------------------


@query_cmd.command(
    "sql",
    cls=RenamedCommand,
    renamed={**DATASET_PATH, "--structures": "--view", "--duckdb-memory": "--max-memory", "--duckdb-threads": "--max-cpus"},
)
@_dataset_path_option
@click.option(
    "--sql",
    "sql_query",
    help="SQL query to execute against the dataset",
    required=True,
    type=str,
)
@click.option(
    "--output",
    help="Output file path. If not specified, results go to stdout.",
    type=click.Path(dir_okay=False, path_type=Path),
)
@click.option(
    "--output-format",
    help="Output format for results",
    type=click.Choice(["csv", "tsv", "parquet", "json"]),
    default="csv",
)
@click.option(
    "--view",
    "structures",
    multiple=True,
    help="View to load; repeatable (default: all found)",
    type=click.Choice(_VALID_STRUCTURES, case_sensitive=False),
)
@duckdb_resource_options
@click.option("--verbose", help="Enable verbose logging", is_flag=True)
def query_sql_cmd(**kwargs):
    """Run an arbitrary SQL query against a QPX dataset.

    Opens the dataset, registers all (or selected) data structures as
    DuckDB tables, then executes the provided SQL. Table names match
    the QPX structure names: psm, feature, pg, mz, sample, run, etc.

    \b
    Examples:
        # Count features per run
        qpxc query sql \\
            --dataset ./PXD014414 \\
            --sql "SELECT run_file_name, COUNT(*) AS n FROM feature GROUP BY 1"

    \b
        # Join feature with run, export to CSV
        qpxc query sql \\
            --dataset ./PXD014414 \\
            --sql "SELECT f.sequence, r.run_file_name FROM feature f JOIN run r USING (run_file_name)" \\
            --output results.csv

    \b
        # Load only the psm view
        qpxc query sql \\
            --dataset ./PXD014414 \\
            --sql "SELECT COUNT(*) FROM psm" \\
            --view psm
    """
    dataset_path = kwargs["dataset_path"]
    sql_query = kwargs["sql_query"]
    output = kwargs["output"]
    output_format = kwargs["output_format"]
    structures = kwargs["structures"]
    verbose = kwargs["verbose"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    _require_file_for_parquet(output, output_format)
    import qpx

    with qpx.open_dataset(dataset_path, structures=list(structures) or None) as ds:
        logger.info(f"Opened dataset: {ds}")
        logger.info(f"Executing SQL: {sql_query}")

        result = ds.sql(sql_query)

        if output:
            count = _write_output(result, output, output_format)
            click.echo(f"Query results written to: {output} ({count} rows)")
        else:
            _print_table(result, output_format)


# ---------------------------------------------------------------------------
# Filter
# ---------------------------------------------------------------------------


@query_cmd.command("filter", cls=RenamedCommand, renamed={**DATASET_PATH, "--structure": "--view"})
@_dataset_path_option
@click.option(
    "--view",
    "structure",
    help="QPX view to filter (e.g., feature, psm, pg)",
    required=True,
    type=click.Choice(_VALID_STRUCTURES, case_sensitive=False),
)
@click.option(
    "--condition",
    help="SQL WHERE condition (e.g., 'charge > 2 AND global_qvalue < 0.01')",
    required=True,
    type=str,
)
@click.option(
    "--columns",
    help="Comma-separated list of columns to include in output (default: all)",
)
@click.option(
    "--limit",
    help="Maximum number of rows to return",
    type=int,
)
@click.option(
    "--output",
    help="Output file path. If not specified, results go to stdout.",
    type=click.Path(dir_okay=False, path_type=Path),
)
@click.option(
    "--output-format",
    help="Output format for results",
    type=click.Choice(["csv", "tsv", "parquet", "json"]),
    default="csv",
)
@click.option("--verbose", help="Enable verbose logging", is_flag=True)
def query_filter_cmd(**kwargs):
    """Filter a QPX data structure by a SQL condition.

    Opens the dataset, applies the filter condition to the specified
    structure, and returns the matching rows.

    \b
    Examples:
        # Filter features by charge and q-value
        qpxc query filter \\
            --dataset ./PXD014414 \\
            --view feature \\
            --condition "charge > 2 AND global_qvalue < 0.01"

    \b
        # Filter PSMs, select specific columns
        qpxc query filter \\
            --dataset ./PXD014414 \\
            --view psm \\
            --condition "is_decoy = false" \\
            --columns "sequence,charge,score" \\
            --limit 100

    \b
        # Export filtered protein groups to parquet
        qpxc query filter \\
            --dataset ./PXD014414 \\
            --view pg \\
            --condition "global_qvalue < 0.01" \\
            --output filtered_pg.parquet \\
            --output-format parquet
    """
    dataset_path = kwargs["dataset_path"]
    structure = kwargs["structure"]
    condition = kwargs["condition"]
    columns = kwargs["columns"]
    limit = kwargs["limit"]
    output = kwargs["output"]
    output_format = kwargs["output_format"]
    verbose = kwargs["verbose"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    _require_file_for_parquet(output, output_format)
    import qpx

    with qpx.open_dataset(dataset_path, structures=[structure]) as ds:
        structure_attr = "dataset_meta" if structure == "dataset" else structure
        struct = getattr(ds, structure_attr, None)
        if struct is None:
            raise click.ClickException(
                f"Structure '{structure}' not found in dataset at {dataset_path}. Available: {ds.available_structures}"
            )

        logger.info(f"Filtering {structure}: {condition}")
        query = struct.filter(condition)

        if columns:
            col_list = [c.strip() for c in columns.split(",")]
            query = query.select(*col_list)

        if limit is not None:
            query = query.limit(limit)

        result = ds.sql(query.query.build_sql())

        if output:
            count = _write_output(result, output, output_format)
            click.echo(f"Filtered {structure}: {count} rows written to {output}")
        else:
            count = _print_table(result, output_format)
            click.echo(f"\n--- {count} rows ---", err=True)


# ---------------------------------------------------------------------------
# Head
# ---------------------------------------------------------------------------


@query_cmd.command("head", cls=RenamedCommand, renamed={**DATASET_PATH, "--structure": "--view"})
@_dataset_path_option
@click.option(
    "--view",
    "structure",
    help="QPX view to inspect (e.g., feature, psm, pg)",
    required=True,
    type=click.Choice(_VALID_STRUCTURES, case_sensitive=False),
)
@click.option(
    "-n",
    "--rows",
    help="Number of rows to display",
    default=10,
    type=int,
)
@click.option(
    "--columns",
    help="Comma-separated list of columns to include (default: all)",
)
@click.option(
    "--output-format",
    help="Output format for results",
    type=click.Choice(["csv", "tsv", "table"]),
    default="table",
)
@click.option("--verbose", help="Enable verbose logging", is_flag=True)
def query_head_cmd(
    dataset_path: Path,
    structure: str,
    rows: int,
    columns: Optional[str],
    output_format: str,
    verbose: bool,
):
    """Show the first N rows of a QPX data structure.

    A quick way to peek at the contents of any QPX data structure
    within a dataset.

    \b
    Examples:
        # Show first 10 rows of features
        qpxc query head \\
            --dataset ./PXD014414 \\
            --view feature

    \b
        # Show 5 PSM rows with specific columns
        qpxc query head \\
            --dataset ./PXD014414 \\
            --view psm \\
            -n 5 \\
            --columns "sequence,charge,score"
    """
    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    import qpx

    with qpx.open_dataset(dataset_path, structures=[structure]) as ds:
        structure_attr = "dataset_meta" if structure == "dataset" else structure
        struct = getattr(ds, structure_attr, None)
        if struct is None:
            raise click.ClickException(
                f"Structure '{structure}' not found in dataset at {dataset_path}. Available: {ds.available_structures}"
            )

        query = struct.limit(rows)
        if columns:
            col_list = [c.strip() for c in columns.split(",")]
            query = query.select(*col_list)

        df = query.to_df()

        if output_format == "table":
            click.echo(df.to_string(index=False))
        elif output_format == "csv":
            click.echo(df.to_csv(index=False))
        elif output_format == "tsv":
            click.echo(df.to_csv(index=False, sep="\t"))

        total = struct.count()
        click.echo(
            f"\n--- Showing {len(df)} of {total} rows in {structure} ---",
            err=True,
        )


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------


def _json_records(names, rows) -> str:
    """JSON records of the rows DuckDB fetched, ids as decimal strings.

    Ids are 64-bit: above 2**53 a JavaScript number rounds them and lookups by id
    fail, so JSON carries the integers of an ``*_id`` or ``*_ids`` column or nested
    field as strings, also those of a repeated column numbered ``feature_id_1``. A float keeps every
    digit, and NaN and infinities, which JSON cannot hold, become null. Other
    values take the Python form DuckDB gives them, as a DataFrame did: a map is
    an object, its keys as text, and a decimal is a number, whole when its scale
    is 0. A map whose keys repeat as text keeps its keys and values, as DuckDB
    gives a map with list keys.
    """
    import json
    import math
    from decimal import Decimal

    def whole(value):
        return (isinstance(value, int) and not isinstance(value, bool)) or (
            isinstance(value, Decimal) and value.as_tuple().exponent >= 0
        )

    def text(value):
        # A map key, or a value JSON has no type for: bytes as UTF-8, a date or time in ISO format as a value.
        if isinstance(value, (bytes, bytearray)):
            return bytes(value).decode("utf-8", "backslashreplace")
        return str(value)

    def plain(value):
        if isinstance(value, float):
            return value if math.isfinite(value) else None
        if isinstance(value, Decimal):
            return int(value) if whole(value) else float(value)
        if isinstance(value, (list, tuple)):
            return [plain(item) for item in value]
        if isinstance(value, dict):
            keys = [key if isinstance(key, str) else text(key) for key in value]
            if len(set(keys)) < len(keys):
                return {"key": plain(list(value)), "value": plain(list(value.values()))}
            return {key: cell(key, item) for key, item in zip(keys, value.values())}
        return value

    def cell(name, value):
        if name.endswith("_id") and whole(value):
            return str(int(value))
        if name.endswith("_ids") and isinstance(value, (list, tuple)):
            return [str(int(item)) if whole(item) else plain(item) for item in value]
        return plain(value)

    keys = _unique_names(names)
    records = [{key: cell(name, value) for key, name, value in zip(keys, names, row)} for row in rows]
    return json.dumps(
        records,
        indent=2,
        allow_nan=False,
        default=lambda value: value.isoformat() if hasattr(value, "isoformat") else text(value),
    )


def _unique_names(names):
    """Repeated column names numbered as in a DuckDB DataFrame: a, A_1, a_2; ASCII case does not tell names apart."""
    from string import ascii_lowercase, ascii_uppercase

    fold = str.maketrans(ascii_uppercase, ascii_lowercase)
    used, unique_names = set(), []
    for name in names:
        unique, number = name, 0
        while unique.translate(fold) in used:
            number += 1
            unique = f"{name}_{number}"
        used.add(unique.translate(fold))
        unique_names.append(unique)
    return unique_names


def _require_file_for_parquet(output: Optional[Path], fmt: str) -> None:
    """Parquet is written to a file only: stdout takes the text formats."""
    if fmt == "parquet" and output is None:
        raise click.UsageError("--output-format parquet needs --output")


def _render(result, fmt: str):
    """The query result as JSON text, or as an Arrow table with its repeated names numbered, and its row count.

    JSON is made from the rows DuckDB fetches: through Arrow a time zone of a TIMETZ map key, or a UHUGEINT, is lost.
    """
    if fmt == "json":
        rows = result.fetchall()
        return _json_records(result.columns, rows), len(rows)
    table = result.to_arrow()
    return table.rename_columns(_unique_names(table.column_names)), table.num_rows


def _write_output(result, path: Path, fmt: str) -> int:
    """Write a query result to a file in the requested format, and return its row count."""
    data, count = _render(result, fmt)
    path.parent.mkdir(parents=True, exist_ok=True)

    if fmt == "parquet":
        import pyarrow.parquet as pq

        pq.write_table(data, str(path), compression="zstd")
    elif fmt == "json":
        path.write_text(data)
    else:
        _csv_frame(data).to_csv(path, index=False, sep="\t" if fmt == "tsv" else ",")
    return count


def _print_table(result, fmt: str) -> int:
    """Print a query result to stdout in the requested format, and return its row count."""
    data, count = _render(result, fmt)
    sys.stdout.write(data if fmt == "json" else _csv_frame(data).to_csv(index=False, sep="\t" if fmt == "tsv" else ","))
    return count


def _csv_frame(table):
    """The table as a DataFrame for CSV: an integer column with nulls stays integers, not floats."""
    return table.to_pandas(integer_object_nulls=True)
