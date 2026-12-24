"""Convert CLI spectronaut implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.resources import convert_resource_options
from qpx.core.constants import FEATURE, FRAGMENT, PG, RUN, SAMPLE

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


@click.command("spectronaut")
@click.option(
    "--report-path",
    help="Spectronaut report file path (TSV, gzipped TSV or Parquet)",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--sdrf-file",
    help="SDRF metadata file path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--qvalue-threshold",
    help=(
        "Optional q-value threshold. Unset (the default) converts the report as "
        "reported — no filtering. When given, the feature and fragment views "
        "filter on the precursor q-value."
    ),
    default=None,
    type=float,
)
@_output_folder_option
@click.option("--fragments", is_flag=True, help="Also write the report's F.* columns as the fragment view")
@_output_prefix_option
@_max_memory_option
@_max_cpus_option
@convert_resource_options(estimates=False)
@_project_accession_option
@_verbose_option
@_dataset_metadata_options
def convert_spectronaut_cmd(**kwargs):
    """Convert Spectronaut report to QPX format.

    Reads a Spectronaut report TSV file and converts feature-level and
    protein-group quantification data into QPX Parquet format.

    \b
    Examples:
        # Feature + protein groups
        qpxc convert spectronaut \\
            --report-path report.tsv \\
            --output-folder ./qpx_output

    \b
        # With SDRF metadata
        qpxc convert spectronaut \\
            --report-path report.tsv \\
            --sdrf-file data.sdrf.tsv \\
            --output-folder ./qpx_output
    """
    report_path = kwargs["report_path"]
    sdrf_file = kwargs["sdrf_file"]
    qvalue_threshold = kwargs["qvalue_threshold"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    max_memory = kwargs["max_memory"]
    max_cpus = kwargs["max_cpus"]
    project_accession = kwargs["project_accession"]
    verbose = kwargs["verbose"]
    metadata = kwargs["metadata"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    output_folder.mkdir(parents=True, exist_ok=True)
    prefix = output_prefix or "spectronaut"

    from qpx.converters.spectronaut import SpectronautConverter

    converter = SpectronautConverter(
        report_path=report_path,
        sdrf_path=sdrf_file,
        max_memory=max_memory,
        max_cpus=max_cpus,
    )
    available = converter.available_views()
    views = {
        **dict.fromkeys(available, True),
        FRAGMENT: kwargs["fragments"] and FEATURE in available,
        SAMPLE: sdrf_file,
        RUN: sdrf_file,
    }
    with _conversion_folder(output_folder, prefix, views, metadata) as folder:
        if FEATURE in available:
            converter.convert_features(
                qvalue_threshold=qvalue_threshold,
                output_folder=folder,
                output_prefix=prefix,
                fragments=kwargs["fragments"],
            )
        if PG in available:
            converter.convert_pg(output_folder=folder, output_prefix=prefix)

        if sdrf_file:
            converter.convert_sdrf(output_folder=folder, prefix=prefix)
        converter.write_ontology(folder, prefix=prefix)
        converter.write_provenance(folder, prefix=prefix)
        converter.write_dataset(folder, prefix=prefix, project_accession=project_accession)
        _finish_conversion(folder, prefix, project_accession, metadata)

    click.echo(f"Spectronaut conversion complete. Output: {output_folder}")
