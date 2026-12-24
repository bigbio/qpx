"""Convert CLI TopPIC implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.resources import convert_resource_options
from qpx.core.constants import PROTEOFORM_COMPOSITION, PRSM, RUN

from .options import _dataset_metadata_options, _max_cpus_option, _max_memory_option, _output_folder_option, _verbose_option
from .output import _conversion_folder
from .postprocess import _finish_conversion


@click.command("toppic")
@click.option(
    "--prsm-path",
    help="Input TopPIC PrSM XML (e.g. *_prsm.xml or *_prsm_cutoff.xml)",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--proteoform-path",
    help="Input TopPIC proteoform XML (e.g. *_proteoform.xml); the proteoform view is aggregated from the PrSMs when omitted",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@_output_folder_option
@click.option(
    "--output-prefix",
    help="Prefix for output file names",
    default="toppic",
)
@click.option(
    "--run-file-name",
    help="Run name for every row; the base name of the PrSM's file_name by default",
)
@click.option(
    "--max-qvalue",
    help="Keep PrSMs at or below this PrSM-level q-value (top-down proteoforms use their proteoform-level q-value)",
    type=float,
    default=None,
)
@click.option(
    "--mzml-dir",
    help="Directory of the run's mzML files: attach peaks to PrSMs identified from a single scan",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default=None,
)
@click.option(
    "--project-accession",
    help="PRIDE / ProteomeXchange accession (e.g. PXD054720)",
)
@_max_memory_option
@_max_cpus_option
@convert_resource_options
@_verbose_option
@_dataset_metadata_options
def convert_toppic_cmd(**kwargs):
    """Convert TopPIC results to a QPX dataset.

    Writes the top-down views: ``prsm`` (one row per proteoform-spectrum match)
    and ``proteoform_composition`` (one row per proteoform), with the dataset, provenance
    and run metadata.

    \b
    Examples:
        # Convert a PrSM file and its proteoform file
        qpxc convert toppic \\
            --prsm-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_prsm.xml \\
            --proteoform-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_proteoform.xml \\
            --output-folder ./qpx_output

    \b
        # Convert the PrSM file only, at a 1% PrSM-level q-value
        qpxc convert toppic \\
            --prsm-path 20260508_C4_histone_calf_HCD30_1ug_1_ms2_toppic_prsm.xml \\
            --max-qvalue 0.01 \\
            --output-folder ./qpx_output
    """
    prsm_path = kwargs["prsm_path"]
    proteoform_path = kwargs["proteoform_path"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    run_file_name = kwargs["run_file_name"]
    max_qvalue = kwargs["max_qvalue"]
    mzml_dir = kwargs["mzml_dir"]
    project_accession = kwargs["project_accession"]
    verbose = kwargs["verbose"]
    metadata = kwargs["metadata"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    from qpx.converters.toppic.converter import ToppicConverter

    views = dict.fromkeys((PRSM, PROTEOFORM_COMPOSITION, RUN), True)
    with _conversion_folder(output_folder, output_prefix, views, metadata) as folder:
        ToppicConverter().convert(
            prsm_path=prsm_path,
            output_folder=folder,
            output_prefix=output_prefix,
            proteoform_path=proteoform_path,
            run_file_name=run_file_name,
            max_qvalue=max_qvalue,
            mzml_dir=mzml_dir,
            project_accession=project_accession,
        )
        _finish_conversion(folder, output_prefix, project_accession, metadata)

    click.echo(f"TopPIC conversion complete. Output: {output_folder}")
