"""Convert CLI fragpipe implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.resources import convert_resource_options
from qpx.core.constants import FEATURE, PEPMAP, PG, PSM, RUN, SAMPLE
from qpx.core.engine import set_command_resources
from qpx.core.memory import DUCKDB_FLOOR, active_limit, megabytes

from .options import (
    _dataset_metadata_options,
    _max_cpus_option,
    _max_memory_option,
    _output_folder_option,
    _output_prefix_option,
    _project_accession_option,
    _verbose_option,
)
from .output import _conversion_folder
from .postprocess import _finish_conversion

logger = logging.getLogger(__name__)

# Estimate the larger of the PSM batch and the feature batch with its PSM lookup.
# At a 256 MiB DuckDB share, PXD085647 (TMT) and PXD041421 with only psm.tsv
# peaked at 405 and 728 MB, against estimates of 481 and 733 MB. PXD041421 (LFQ)
# peaked at 1035 MB there, but at 1071 to 1131 MB in 14 conversions under the
# 1130MB it was estimated to need then, which stopped one of them; its estimate
# is 1173 MB. The ion and protein tables compress about 3:1 and the PSMs 5:1.
_CONVERSION_BYTES = 2_000_000
_ION_BYTES_PER_BYTE = 12
_PSM_BYTES_PER_BYTE = 7.8
_TMT_REPORT_BYTES_PER_BYTE = 4
_ANNOTATION_FILES = ("sdrf_file", "experiment_annotation_file", "annotation_file")


def _input_bytes(path: Path | None, gzip_multiplier: float = 1) -> int:
    """Estimate the size feeding a reader from the plain or gzipped table's size."""
    if path is None:
        return 0
    size = path.stat().st_size
    return int(gzip_multiplier * size) if path.suffix.lower() == ".gz" else size


def _fit_to_limit(options: dict) -> tuple[str | None, int | None]:
    """Fit the FragPipe tables before loading the plex annotation or writing views."""
    limit = active_limit()
    if limit is None:
        return options["max_memory"], options["max_cpus"]

    psms = _input_bytes(options["psm_file"], 5.5)
    ions = _input_bytes(options["ion_file"], 3.1)
    metadata = _input_bytes(options["pg_file"], 3.1) + sum(_input_bytes(options[key]) for key in _ANNOTATION_FILES)
    tmt_bytes = _input_bytes(options["tmt_report"], 3.1) if options["annotation_file"] else 0
    batches = max(int(_PSM_BYTES_PER_BYTE * psms), _ION_BYTES_PER_BYTE * ions + psms)
    outside_duckdb = _CONVERSION_BYTES + batches + metadata + _TMT_REPORT_BYTES_PER_BYTE * tmt_bytes

    def peak(share: int) -> int:
        return share + outside_duckdb

    limit.require(peak(DUCKDB_FLOOR))
    share = limit.share(peak)
    threads = limit.duckdb_threads(share)
    memory = f"{share}B"
    set_command_resources(memory, threads)
    logger.info(
        "Under --max-memory %s, DuckDB gets %s on %d threads for the FragPipe tables", limit.text, megabytes(share), threads
    )
    return memory, threads


@click.command("fragpipe")
@click.option(
    "--psm-file",
    help="FragPipe psm.tsv file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--ion-file",
    help="FragPipe combined_ion.tsv file, or a plex's ion.tsv with --annotation-file (for feature conversion)",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--pg-file",
    help="FragPipe combined_protein.tsv file, or a plex's protein.tsv with --annotation-file (for PG conversion)",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--sdrf-file",
    help="SDRF metadata file (for sample/run conversion)",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--experiment-annotation-file",
    help=(
        "FragPipe experiment_annotation.tsv mapping the experiments of --ion-file and --pg-file to "
        "member raw files; without it, or an SDRF whose source names are the experiments, each "
        "experiment is written as a run of its own name"
    ),
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--annotation-file",
    help=(
        "annotation.txt of one TMT/iTRAQ plex, whose lines map a channel to its sample column; "
        "reads the reporter quantities of --ion-file and --pg-file, and needs --psm-file for the plex's raw runs"
    ),
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--tmt-report",
    help="TMT-Integrator abundance_protein_*.tsv, added to the pg view as the log2 abundance of each channel; needs --annotation-file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@_output_folder_option
@_output_prefix_option
@_max_memory_option
@_max_cpus_option
@convert_resource_options
@_project_accession_option
@_verbose_option
@_dataset_metadata_options
def convert_fragpipe_cmd(**kwargs):
    """Convert FragPipe output to QPX format.

    Reads FragPipe result files and converts them into QPX Parquet format.
    Supports psm.tsv, combined_ion.tsv, and combined_protein.tsv.

    \b
    Examples:
        # Convert PSMs only
        qpxc convert fragpipe \\
            --psm-file psm.tsv \\
            --output-folder ./qpx_output

    \b
        # Convert features + protein groups
        qpxc convert fragpipe \\
            --ion-file combined_ion.tsv \\
            --pg-file combined_protein.tsv \\
            --sdrf-file metadata.sdrf.tsv \\
            --experiment-annotation-file experiment_annotation.tsv \\
            --output-folder ./qpx_output

    \b
        # One TMT plex: convert each plex with its own prefix
        qpxc convert fragpipe \\
            --psm-file plex1/psm.tsv \\
            --ion-file plex1/ion.tsv \\
            --pg-file plex1/protein.tsv \\
            --annotation-file plex1/annotation.txt \\
            --sdrf-file study.sdrf.tsv \\
            --output-folder ./qpx_output \\
            --output-prefix plex1
    """
    psm_file = kwargs["psm_file"]
    ion_file = kwargs["ion_file"]
    pg_file = kwargs["pg_file"]
    sdrf_file = kwargs["sdrf_file"]
    experiment_annotation_file = kwargs["experiment_annotation_file"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    project_accession = kwargs["project_accession"]
    verbose = kwargs["verbose"]
    metadata = kwargs["metadata"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    if not any([psm_file, ion_file, pg_file]):
        raise click.ClickException("No input files provided. Supply at least one of --psm-file, --ion-file, or --pg-file.")
    if kwargs["tmt_report"] and not kwargs["annotation_file"]:
        raise click.UsageError("--tmt-report needs --annotation-file, which names the samples of its channels")

    output_folder.mkdir(parents=True, exist_ok=True)
    prefix = output_prefix or "fragpipe"

    max_memory, max_cpus = _fit_to_limit(kwargs)
    from qpx.converters.fragpipe import FragPipeConverter

    views = {PSM: psm_file, FEATURE: ion_file, PEPMAP: ion_file, PG: pg_file, SAMPLE: sdrf_file, RUN: sdrf_file}
    with _conversion_folder(output_folder, prefix, views, metadata) as folder:
        converter = FragPipeConverter(output_directory=folder, max_memory=max_memory, max_cpus=max_cpus)
        if kwargs["annotation_file"]:
            converter.load_plex(kwargs["annotation_file"], kwargs["tmt_report"])
        converter.convert(
            psm_file=psm_file,
            ion_file=ion_file,
            pg_file=pg_file,
            sdrf_file=sdrf_file,
            experiment_annotation_file=experiment_annotation_file,
            output_prefix=prefix,
            project_accession=project_accession,
        )
        _finish_conversion(folder, prefix, project_accession, metadata)

    click.echo(f"FragPipe conversion complete. Output: {output_folder}")
