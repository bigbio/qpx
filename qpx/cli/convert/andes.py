"""Convert CLI andes implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.resources import convert_resource_options
from qpx.core.constants import DATASET, PROTEIN, PSM, RUN, SAMPLE

from .options import (
    _dataset_metadata_options,
    _fasta_option,
    _max_cpus_option,
    _max_memory_option,
    _mudata_option,
    _output_folder_option,
    _verbose_option,
)
from .output import _conversion_folder
from .postprocess import _finish_conversion


@click.command("andes")
@click.option(
    "--andes-dir",
    help=(
        "Directory written by andes --output-parquet: psms.parquet, search_params.parquet and, "
        "when andes quantifies, quantms.feature.parquet and its protein groups, quantms.pg.parquet"
    ),
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@_output_folder_option
@click.option("--output-prefix", help="Prefix for output file names", default="andes", show_default=True)
@click.option(
    "--sdrf-file",
    help="SDRF of the runs: writes the sample and run views",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--project-accession",
    help="PRIDE / ProteomeXchange accession (e.g. PXD020192)",
)
@_fasta_option
@_mudata_option
@_max_memory_option
@_max_cpus_option
@convert_resource_options(estimates=False)
@_verbose_option
@_dataset_metadata_options
def convert_andes_cmd(**kwargs):
    """Convert the output of the andes search engine to QPX format.

    Reads the directory andes writes with --output-parquet: each hit andes reports
    becomes a psm row linked to its feature, and the feature and pg views andes writes
    are brought to the current specification.

    \b
    Examples:
        # Convert an andes TMT run with its SDRF
        qpxc convert andes \\
            --andes-dir run.idparquet \\
            --sdrf-file PDC000734.sdrf.tsv \\
            --output-folder ./qpx_output
    """
    andes_dir = kwargs["andes_dir"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    sdrf_file = kwargs["sdrf_file"]
    project_accession = kwargs["project_accession"]
    fasta = kwargs["fasta"]
    metadata = kwargs["metadata"]

    if kwargs["verbose"]:
        logging.getLogger().setLevel(logging.DEBUG)

    from qpx.converters.andes.converter import PSMS_FILE, SEARCH_PARAMS_FILE, AndesConverter, quantification_files
    from qpx.transforms.accession_normalizer import written_bare

    quantified = quantification_files(andes_dir)
    views = {
        **quantified,
        PSM: andes_dir / PSMS_FILE,
        DATASET: andes_dir / SEARCH_PARAMS_FILE,
        SAMPLE: sdrf_file,
        RUN: sdrf_file,
        # The protein view describes the proteins of the feature and pg views.
        PROTEIN: fasta and quantified,
    }
    with _conversion_folder(output_folder, output_prefix, views, metadata) as folder, written_bare(folder, output_prefix):
        try:
            AndesConverter().convert(
                andes_dir=andes_dir,
                output_folder=folder,
                output_prefix=output_prefix,
                sdrf_path=sdrf_file,
                project_accession=project_accession,
            )
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc
        _finish_conversion(folder, output_prefix, project_accession, metadata, fasta=fasta, mudata=kwargs["mudata"])

    click.echo(f"andes conversion complete. Output: {output_folder}")
