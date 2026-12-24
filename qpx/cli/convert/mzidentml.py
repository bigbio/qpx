"""Convert CLI mzidentml implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.resources import convert_resource_options
from qpx.core.constants import PEPMAP, PG, PROTEOFORM_COMPOSITION, PRSM, PSM, RUN

from .options import _dataset_metadata_options, _max_cpus_option, _max_memory_option, _output_folder_option, _verbose_option
from .output import _conversion_folder
from .postprocess import _finish_conversion


@click.command("mzidentml")
@click.option(
    "--mzid-path",
    help="Input mzIdentML (.mzid) file path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@_output_folder_option
@click.option(
    "--output-prefix",
    help="Prefix for output file names",
    default="mzidentml",
)
@click.option(
    "--mgf-path",
    help="Optional MGF file: index= spectrum references become the scan numbers it records",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--include-spectra",
    help="Attach mz_array and intensity_array from MGF to PSM records (bottom-up) or from the mzML of each SpectraData location to prsm records (--top-down)",
    is_flag=True,
    default=False,
)
@click.option(
    "--mzml-dir",
    help="Directory holding the mzML files of a top-down file, when their SpectraData locations are not readable (with --top-down --include-spectra)",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default=None,
)
@click.option(
    "--rank1-only",
    help="Keep only the first-ranked hit of each spectrum",
    is_flag=True,
    default=False,
)
@click.option(
    "--top-down",
    help="Top-down results: write the prsm and proteoform_composition views instead of psm, pg and pepmap",
    is_flag=True,
    default=False,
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
def convert_mzidentml_cmd(**kwargs):
    """Convert mzIdentML file to QPX dataset.

    Supports mzIdentML 1.1, 1.2 and 1.3, with the cross-links (inter-peptide,
    looplinks, noncovalent) that 1.2 and 1.3 encode.
    Produces a full QPX dataset including PSM, pepmap, provenance,
    ontology, and dataset metadata.

    \b
    Examples:
        # Convert a standard mzIdentML file
        qpxc convert mzidentml \\
            --mzid-path results.mzid \\
            --output-folder ./qpx_output

    \b
        # Convert a cross-linking mzIdentML file
        qpxc convert mzidentml \\
            --mzid-path crosslinks.mzid \\
            --output-folder ./qpx_output \\
            --output-prefix xl_experiment

    \b
        # Convert with spectra from MGF
        qpxc convert mzidentml \\
            --mzid-path results.mzid \\
            --mgf-path spectra.mgf \\
            --include-spectra \\
            --output-folder ./qpx_output

    \b
        # Convert with project accession
        qpxc convert mzidentml \\
            --mzid-path results.mzid \\
            --output-folder ./qpx_output \\
            --project-accession PXD054720
    """
    mzid_path = kwargs["mzid_path"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    mgf_path = kwargs["mgf_path"]
    include_spectra = kwargs["include_spectra"]
    project_accession = kwargs["project_accession"]
    verbose = kwargs["verbose"]
    metadata = kwargs["metadata"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)
    if kwargs["top_down"] and mgf_path is not None:
        raise click.UsageError("--mgf-path reads bottom-up spectra; a --top-down conversion takes its spectra from mzML")
    if kwargs["mzml_dir"] is not None and not (kwargs["top_down"] and include_spectra):
        raise click.UsageError("--mzml-dir is read only with --top-down --include-spectra")

    if kwargs["top_down"]:
        from qpx.converters.mzidentml.topdown import MzIdentMLTopDownConverter
        from qpx.core.memory import active_limit, hold_less_freed_memory

        # No estimate of a top-down peak to check the limit against: keep to two arenas, as the commands without one do.
        if active_limit() is not None:
            hold_less_freed_memory()
        views = dict.fromkeys((PRSM, PROTEOFORM_COMPOSITION, RUN), True)
        with _conversion_folder(output_folder, output_prefix, views, metadata) as folder:
            MzIdentMLTopDownConverter().convert(
                mzid_path=mzid_path,
                output_folder=folder,
                output_prefix=output_prefix,
                rank1_only=kwargs["rank1_only"],
                include_spectra=include_spectra,
                mzml_dir=kwargs["mzml_dir"],
                project_accession=project_accession,
            )
            _finish_conversion(folder, output_prefix, project_accession, metadata)
        click.echo(f"Top-down mzIdentML conversion complete. Output: {output_folder}")
        return

    from qpx.converters.mzidentml.converter import MzIdentMLConverter

    views = dict.fromkeys((PSM, PG, PEPMAP), True)
    with _conversion_folder(output_folder, output_prefix, views, metadata) as folder:
        MzIdentMLConverter().convert(
            mzid_path=mzid_path,
            output_folder=folder,
            output_prefix=output_prefix,
            mgf_path=mgf_path,
            include_spectra=include_spectra,
            project_accession=project_accession,
            rank1_only=kwargs["rank1_only"],
        )
        _finish_conversion(folder, output_prefix, project_accession, metadata)

    click.echo(f"mzIdentML conversion complete. Output: {output_folder}")
