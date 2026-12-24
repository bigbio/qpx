"""Transform CLI relayout implementation."""

from __future__ import annotations

import logging
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional

import click

from qpx.cli.resources import duckdb_resource_options

from .dataset import _copy_dataset_files, _gene_map_dataset_prefix, _refresh_dataset_mudata, _stage_dataset_integrity


def _sort_keys(view: str, sort_by: Optional[str]) -> tuple[str, ...]:
    """The columns a view is sorted by: ``--sort-by``, or the view's default."""
    from qpx.transforms.relayout import DEFAULT_SORT_KEYS

    if sort_by:
        return tuple(column.strip() for column in sort_by.split(","))
    if view not in DEFAULT_SORT_KEYS:
        raise click.UsageError(f"{view} has no default sort order: give it with --sort-by")
    return DEFAULT_SORT_KEYS[view]


def _refuse_partitioned_references(dataset: Path, sort_keys: dict) -> None:
    """A partitioned view holding ids relayout renumbers would keep the old ones, as only flat views are rewritten."""
    import pyarrow.parquet as pq

    from qpx.transforms.relayout import ID_REFERENCES, ORDINAL_IDS

    renumbered = {view for view in sort_keys if view in ORDINAL_IDS}
    for view, references in ID_REFERENCES.items():
        columns = {column.split(".", maxsplit=1)[0] for column, target in references.items() if target in renumbered}
        if not columns:
            continue
        for path in (dataset / view).rglob("*.parquet"):
            # A Hive partition key is a column too, named by the folders: feature_id=12/.
            keys = {part.split("=", 1)[0] for part in path.relative_to(dataset / view).parts[:-1] if "=" in part}
            if columns & (keys | set(pq.read_schema(path).names)):
                raise click.ClickException(f"Partitioned {view} data holds ids relayout renumbers; use flat Parquet views")


def _output_folder(dataset: Path, output_folder: Optional[Path]) -> Path:
    """The folder relayout writes to: the dataset itself, or a copy of it in *output_folder*, outside the dataset."""
    if output_folder is None:
        return dataset
    out_dir = output_folder.resolve()
    if dataset == out_dir or dataset in out_dir.parents:
        raise click.UsageError("--output-folder must be outside the dataset")
    _copy_dataset_files(dataset, out_dir)
    return out_dir


def _relayout_into(
    dataset: Path,
    prefix: str,
    out_dir: Path,
    sort_keys: dict[str, tuple[str, ...]],
    *,
    row_group_size: int,
) -> None:
    """Write the views of *sort_keys* sorted to a staging folder in *out_dir*, then move them and the integrity record in."""
    from qpx.dataset import Dataset
    from qpx.transforms.relayout import relayout_dataset

    with TemporaryDirectory(prefix=".relayout_tmp-", dir=out_dir) as temporary:
        staging = Path(temporary)
        try:
            done = relayout_dataset(dataset, prefix, staging, sort_keys, row_group_size=row_group_size)
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc
        for name, what in done.items():
            click.echo(f"  {name}: {what}")
        moves = [(staging / name, out_dir / name) for name in done]
        with Dataset(str(dataset), file_prefix=prefix) as qpx_dataset:
            metadata = _stage_dataset_integrity(qpx_dataset, prefix, staging, out_dir)
        if metadata is not None:
            moves.append(metadata)
        for source, target in moves:
            source.replace(target)


@click.command("relayout")
@click.option(
    "--dataset",
    required=True,
    help="Path to a QPX dataset directory",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@click.option("--in-place", is_flag=True, help="Replace the dataset's files instead of writing to --output-folder")
@click.option(
    "--output-folder",
    default=None,
    help="Write a sorted copy here (must be empty and outside the dataset)",
    type=click.Path(file_okay=False, path_type=Path),
)
@click.option("--view", "views", multiple=True, help="View to sort; repeatable (default: every one of feature, pg, psm, mz, xic)")
@click.option(
    "--sort-by", default=None, help="Comma-separated sort columns, run_batch for batches of runs; needs exactly one --view"
)
@click.option(
    "--row-group-size",
    default=None,
    type=click.IntRange(min=1),
    help="Rows per row group, fewer when a group would exceed about 256 MB (default: 131072)",
)
@duckdb_resource_options
@click.option("--verbose", help="Enable verbose logging", is_flag=True)
def transform_relayout_cmd(**options):
    """Sort a dataset's views for selective reads, for publishing.

    Rows are sorted within each view, written in row groups with a page index,
    and the order is recorded in the footer (``sorting_columns`` and
    ``qpx.sort_order``). By default psm is sorted by peptidoform, charge, run and
    scan, which suits peptide lookups; feature and pg are sorted by batches of
    runs and within one by protein, then feature by peptidoform, charge and run
    and pg by its runs and label, which suits protein and run lookups; mz is sorted
    by run then scan, and xic by peptidoform, charge, transition, run and label,
    which keeps the traces of one transition across runs together. A sorted
    feature, pg or psm view gets the ids 1, 2, 3, ... in its new row order
    (footer identity_source=provided), and the columns of other views that hold
    them are rewritten. The name-value columns keep their physical layout and
    any qpx.struct_lists footer. Measured values of a sorted view are rounded to
    what their measurement supports. Intensities and mass errors keep 12
    mantissa bits, retention times and ion mobility 16
    (footer qpx.mantissa_bits); scores, q-values, PEP and m/z keep every bit.
    The dataset's h5mu, if any, is rebuilt when feature or pg is sorted. Run it
    last: gene-map and migrate rewrite a view with lists and without the
    recorded sort order.

    \b
    Example:
        qpxc transform relayout --dataset ./qpx_output --output-folder ./qpx_sorted
    """
    from qpx.transforms.relayout import DEFAULT_SORT_KEYS
    from qpx.writers.encoding import ROW_GROUP_ROWS

    if options["verbose"]:
        logging.getLogger().setLevel(logging.DEBUG)
    dataset, output_folder = options["dataset"].resolve(), options["output_folder"]
    if options["in_place"] == (output_folder is not None):
        raise click.UsageError("Specify exactly one of --in-place and --output-folder")
    if options["sort_by"] and len(options["views"]) != 1:
        raise click.UsageError("--sort-by needs exactly one --view")
    prefix = _gene_map_dataset_prefix(dataset, command="relayout")
    views = options["views"] or [view for view in DEFAULT_SORT_KEYS if (dataset / f"{prefix}.{view}.parquet").is_file()]
    sort_keys = {view: _sort_keys(view, options["sort_by"]) for view in views}
    _refuse_partitioned_references(dataset, sort_keys)
    out_dir = _output_folder(dataset, output_folder)

    _relayout_into(
        dataset,
        prefix,
        out_dir,
        sort_keys,
        row_group_size=options["row_group_size"] or ROW_GROUP_ROWS,
    )
    # The h5mu holds feature and pg values, which sorting rounded.
    if "feature" in sort_keys or "pg" in sort_keys:
        _refresh_dataset_mudata(out_dir, prefix)
    click.echo(f"Relayout complete. Output: {out_dir}")
