"""Convert CLI andes implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.resources import convert_resource_options

from .options import (
    _dataset_metadata_options,
    _fasta_option,
    _max_cpus_option,
    _max_memory_option,
    _mudata_option,
    _output_folder_option,
    _verbose_option,
)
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
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    project_accession = kwargs["project_accession"]

    if kwargs["verbose"]:
        logging.getLogger().setLevel(logging.DEBUG)

    from qpx.converters.andes import AndesConverter
    from qpx.transforms.accession_normalizer import written_bare

    with written_bare(output_folder, output_prefix):
        try:
            AndesConverter().convert(
                andes_dir=kwargs["andes_dir"],
                output_folder=output_folder,
                output_prefix=output_prefix,
                sdrf_path=kwargs["sdrf_file"],
                project_accession=project_accession,
            )
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc
        _finish_conversion(
            output_folder, output_prefix, project_accession, kwargs["metadata"], fasta=kwargs["fasta"], mudata=kwargs["mudata"]
        )

    click.echo(f"andes conversion complete. Output: {output_folder}")
