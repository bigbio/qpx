"""Transform CLI accessions implementation."""

import logging
import shutil
from pathlib import Path
from typing import Optional

import click

from qpx.cli.renamed import RenamedCommand

from .protein_properties import _validate_destination


def _accession_targets(dataset: Path) -> tuple[str, list[Path]]:
    """The file prefix of the dataset and the view files to normalize."""
    from qpx.transforms.accession_normalizer import accession_view_files
    from qpx.transforms.utils import discover_qpx_file_prefix

    try:
        file_prefix = discover_qpx_file_prefix(dataset)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc

    targets = accession_view_files(dataset, file_prefix)
    if not targets:
        raise click.ClickException(f"No accession-bearing QPX Parquet view found in {dataset}")
    return file_prefix, targets


def _copy_unchanged_accession_files(dataset: Path, out_dir: Path, target_files: list[Path]) -> None:
    """Copy the files that will not be rewritten, including files in partitioned views."""
    from qpx.dataset import Dataset

    rewritten = set(target_files)
    view_names = set(Dataset.structure_names())

    def skip_rewritten(directory, names):
        return {name for name in names if Path(directory, name) in rewritten}

    for path in dataset.iterdir():
        destination = out_dir / path.name
        if path.is_file() and path not in rewritten:
            shutil.copy2(path, destination)
        elif path.name in view_names and path.is_dir():
            shutil.copytree(path, destination, dirs_exist_ok=True, ignore=skip_rewritten)


def _refresh_derived_files(out_dir: Path, prefix: str) -> None:
    """Rebuild the MuData view and the integrity record, when the dataset has them, from the rewritten views."""
    from qpx.cli.convert.postprocess import _refresh_recorded_integrity

    from .dataset import _refresh_dataset_mudata

    _refresh_dataset_mudata(out_dir, prefix)
    _refresh_recorded_integrity(out_dir, prefix)


@click.command("normalize-accessions", cls=RenamedCommand, renamed={"--output": "--output-folder"})
@click.option(
    "--dataset",
    help="Path to a QPX dataset directory",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@click.option(
    "--in-place",
    help="Overwrite original files instead of writing to --output-folder",
    is_flag=True,
)
@click.option(
    "--output-folder",
    "output",
    help="Output directory for the normalized views (required unless --in-place)",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
)
@click.option("--verbose", help="Enable verbose logging", is_flag=True)
def transform_normalize_accessions_cmd(
    dataset: Path,
    in_place: bool,
    output: Optional[Path],
    verbose: bool,
):
    """Strip the protein accessions of a QPX dataset to bare accessions.

        sp|P04114|APOB_HUMAN  →  P04114
        CONTAM_sp|CONTAM_P02768|...  →  CONTAM_P02768

    Normalizes protein accessions in the feature, pg, psm, pepmap, site and
    proteoform views, and moves the entry names into a null pg_names. Every
    convert command already writes bare accessions; use this for datasets
    converted by an earlier qpx. Ids stay as they are, so links survive: a file
    whose identity composite holds an accession (pg_id) is then marked
    identity_source=provided.

    \b
    Examples:
        qpxc transform normalize-accessions --dataset ./my_dataset --in-place

    \b
        # To a new directory (non-destructive)
        qpxc transform normalize-accessions \\
            --dataset ./my_dataset --output-folder ./my_dataset_normalized
    """
    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    _validate_destination(dataset, in_place, output)

    from qpx.transforms.accession_normalizer import normalize_parquet

    prefix, target_files = _accession_targets(dataset)
    out_dir = dataset if in_place else output
    if out_dir != dataset:
        out_dir.mkdir(parents=True, exist_ok=True)
        _copy_unchanged_accession_files(dataset, out_dir, target_files)
    total_changed = 0
    files_changed = 0

    for src in target_files:
        relative_path = src.relative_to(dataset)
        dst = out_dir / relative_path
        dst.parent.mkdir(parents=True, exist_ok=True)
        result = normalize_parquet(parquet_path=src, output_path=dst)
        total_changed += result["accessions_changed"]
        files_changed += bool(result["distinct_changed"])
        click.echo(f"  {relative_path}: {result['rows']:,} rows, {result['accessions_changed']:,} accessions normalized")

    if files_changed:
        _refresh_derived_files(out_dir, prefix)

    click.echo(f"\nDone — {total_changed:,} accessions stripped to bare in {out_dir}")
