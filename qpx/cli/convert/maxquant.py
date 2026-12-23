"""Convert CLI maxquant implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click
from click.core import ParameterSource

from qpx.cli.renamed import RenamedCommand
from qpx.cli.resources import convert_resource_options
from qpx.core.constants import FEATURE, PEPMAP, PG, PROTEIN, PSM, RUN, SAMPLE, SITE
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

# At a 256 MiB DuckDB share, PXD066753, PXD014145 and PXD001819 (gzipped
# and plain evidence) peaked at 428, 841, 773 and 785 MB. The estimates
# (524, 859, 825 and 1167 MB) leave 18%, 2%, 6% and 33% headroom.
# PXD014145 needs the plain evidence factor even without PSMs, peaking at
# 814 MB against 859 MB estimated (5% headroom). With --include-spectra,
# it peaked at 1454 MB against 1488 MB estimated (2% headroom).
# Its PSM-only conversion peaked at 705 MB against 753 MB estimated (6%),
# and at 733 MB against 772 MB estimated (5%) with a 101.7 MB gzipped msms.txt.
_CONVERSION_BYTES = 5_000_000
_EVIDENCE_BYTES_PER_BYTE = 7
_GZ_EVIDENCE_BYTES_PER_BYTE = 16.5
_PSM_BYTES_PER_BYTE = 1.4
_GZ_PSM_BYTES_PER_BYTE = 3.3
_SPECTRA_BYTES_PER_BYTE = 4.65
_GZ_SPECTRA_BYTES_PER_BYTE = 11


def _input_bytes(path: Path | None, per_byte: float, per_gzip_byte: float) -> int:
    """Estimate the memory of a plain or gzipped MaxQuant table from its size."""
    if path is None:
        return 0
    factor = per_gzip_byte if path.suffix.lower() == ".gz" else per_byte
    return int(factor * path.stat().st_size)


def _fit_to_limit(options: dict, views: set[str]) -> tuple[str | None, int | None, bool | None]:
    """Fit the requested tables to the command's memory limit before conversion.

    Returns DuckDB's memory and threads for each table, and whether the tables convert together.
    """
    limit = active_limit()
    if limit is None:
        return options["max_memory"], options["max_cpus"], None

    sites = options["sites_files"]
    use_evidence = bool(views & {"feature", "pg"} or sites)
    evidence = _input_bytes(
        options["evidence_file"] if use_evidence else None, _EVIDENCE_BYTES_PER_BYTE, _GZ_EVIDENCE_BYTES_PER_BYTE
    )
    psm_factors = (
        (_SPECTRA_BYTES_PER_BYTE, _GZ_SPECTRA_BYTES_PER_BYTE)
        if options["spectral_data"]
        else (_PSM_BYTES_PER_BYTE, _GZ_PSM_BYTES_PER_BYTE)
    )
    psms = _input_bytes(options["msms_file"] if "psm" in views else None, *psm_factors)
    groups = _input_bytes(options["protein_groups_file"] if views & {"feature", "pg"} else None, 5, 20)
    site_bytes = max((_input_bytes(path, 10, 40) for path in sites), default=0)
    sdrf = _input_bytes(options["sdrf_file"], 4, 16)
    outside_duckdb = _CONVERSION_BYTES + max(evidence, psms, groups, site_bytes) + sdrf
    # Converted together, the features, PSMs and protein groups each hold a connection and their table at once.
    connections = 1 + len(views & {"psm", "pg"})
    together = _CONVERSION_BYTES + max(evidence + psms + groups, site_bytes) + sdrf

    def peak(share: int) -> int:
        return share + outside_duckdb

    def peak_together(share: int) -> int:
        return connections * share + together

    limit.require(peak(DUCKDB_FLOOR))
    # Together whenever a connection each fits: at the limits up to 16GB where they did, PXD001819, PXD014145 and
    # PXD066753 took 5-31% less time than one after the other and peaked at most 0.1 GiB higher. --max-cpus caps
    # the threads of the command, which each connection would take again.
    cpus_given = click.get_current_context().get_parameter_source("max_cpus") not in (None, ParameterSource.DEFAULT)
    beside = "feature" in views and not cpus_given and peak_together(DUCKDB_FLOOR) <= limit.held()
    share = limit.share(peak_together if beside else peak)
    threads = limit.duckdb_threads(share)
    memory = f"{share}B"
    set_command_resources(memory, threads)
    logger.info(
        "Under --max-memory %s, DuckDB gets %s on %d threads for each MaxQuant table, converted %s",
        limit.text,
        megabytes(share),
        threads,
        "together" if beside else "one after the other",
    )
    return memory, threads, beside


def _maxquant_structures(structures, msms_file, evidence_file, protein_groups_file) -> set[str]:
    """Resolve requested MaxQuant views from options or available inputs."""
    inputs = {
        "psm": ("--msms-file", msms_file),
        "feature": ("--evidence-file", evidence_file),
        "pg": ("--protein-groups-file", protein_groups_file),
    }
    if structures:
        requested = set(structures)
        for view in sorted(requested):
            option, path = inputs[view]
            if not path:
                raise click.UsageError(f"--view {view} needs {option}")
    else:
        # Auto-detect from provided files
        requested = {view for view, (_, path) in inputs.items() if path}
    if not requested:
        raise click.ClickException(
            "No input files provided. Supply at least one of --msms-file, --evidence-file, or --protein-groups-file."
        )

    return requested


@click.command("maxquant", cls=RenamedCommand, renamed={"--structures": "--view", "--spectral-data": "--include-spectra"})
@click.option(
    "--msms-file",
    help="MaxQuant msms.txt file (for PSM conversion)",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--evidence-file",
    help="MaxQuant evidence.txt file (for feature conversion)",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--protein-groups-file",
    help="MaxQuant proteinGroups.txt file (for PG conversion)",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--peptides-file",
    help=(
        "MaxQuant peptides.txt: a peptide it does not find unique to a single protein of the FASTA "
        "(Unique (Proteins) no) is not unique, which evidence.txt's Proteins column does not show"
    ),
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--sites-file",
    "sites_files",
    multiple=True,
    help="MaxQuant <modification>Sites.txt for the site view, such as 'Phospho (STY)Sites.txt'; repeat for several",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--sdrf-file",
    help=(
        "SDRF metadata file: gives the sample and run views, the samples of TMT/iTRAQ reporter channels (without it, "
        "features carry the MS1 intensity only) and, without --evidence-file, the runs of each pg and site experiment; "
        "its fixed modifications are added to PSM and feature peptidoforms"
    ),
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@_output_folder_option
@_output_prefix_option
@click.option(
    "--view",
    "structures",
    multiple=True,
    type=click.Choice(["psm", "feature", "pg"], case_sensitive=False),
    help="View to write: psm, feature or pg; repeatable (default: those the input files allow)",
)
@_max_cpus_option
@_max_memory_option
@convert_resource_options
@click.option(
    "--include-spectra",
    "spectral_data",
    help="Attach mz_array and intensity_array from msms.txt to PSM records, with ion types and charges from Matches",
    is_flag=True,
)
@_project_accession_option
@_verbose_option
@_dataset_metadata_options
def convert_maxquant_cmd(**kwargs):
    """Convert MaxQuant output to QPX format.

    Reads MaxQuant result files (msms.txt, evidence.txt, proteinGroups.txt)
    and writes corresponding QPX Parquet files.

    \b
    Examples:
        # Convert everything
        qpxc convert maxquant \\
            --msms-file msms.txt \\
            --evidence-file evidence.txt \\
            --protein-groups-file proteinGroups.txt \\
            --sdrf-file metadata.sdrf.tsv \\
            --output-folder ./qpx_output

    \b
        # Convert PSMs only
        qpxc convert maxquant \\
            --msms-file msms.txt \\
            --output-folder ./qpx_output \\
            --view psm
    """
    msms_file = kwargs["msms_file"]
    evidence_file = kwargs["evidence_file"]
    protein_groups_file = kwargs["protein_groups_file"]
    sdrf_file = kwargs["sdrf_file"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    structures = kwargs["structures"]
    spectral_data = kwargs["spectral_data"]
    project_accession = kwargs["project_accession"]
    verbose = kwargs["verbose"]
    metadata = kwargs["metadata"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    output_folder.mkdir(parents=True, exist_ok=True)
    prefix = output_prefix or "maxquant"

    requested = _maxquant_structures(structures, msms_file, evidence_file, protein_groups_file)
    max_memory, max_cpus, beside = _fit_to_limit(kwargs, requested)

    from qpx.converters.maxquant import MaxQuantConverter

    converter = MaxQuantConverter(max_memory=max_memory, max_cpus=max_cpus, beside=beside)
    views = {
        PSM: PSM in requested,
        **dict.fromkeys((FEATURE, PEPMAP), FEATURE in requested),
        **dict.fromkeys((PG, PROTEIN), PG in requested),
        SITE: kwargs["sites_files"],
        SAMPLE: sdrf_file,
        RUN: sdrf_file,
    }
    with _conversion_folder(output_folder, prefix, views, metadata) as folder:
        converter.convert(
            msms_file=msms_file,
            evidence_file=evidence_file,
            protein_groups_file=protein_groups_file,
            sdrf_file=sdrf_file,
            output_folder=folder,
            output_prefix=prefix,
            structures=list(requested),
            spectral_data=spectral_data,
            project_accession=project_accession,
            sites_files=kwargs["sites_files"],
            peptides_file=kwargs["peptides_file"],
        )
        _finish_conversion(folder, prefix, project_accession, metadata)

    click.echo(f"MaxQuant conversion complete. Output: {output_folder}")
