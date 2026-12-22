"""Convert CLI cdap implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.renamed import RenamedCommand
from qpx.cli.resources import convert_resource_options

from .options import (
    _dataset_metadata_options,
    _max_cpus_option,
    _max_memory_option,
    _output_folder_option,
    _verbose_option,
)
from .output import _conversion_folder
from .postprocess import _finish_conversion


@click.command("cdap", cls=RenamedCommand, renamed={"--structures": "--view"})
@click.option(
    "--psm-dir",
    help="Directory containing CDAP *.psm files for one study",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@_output_folder_option
@click.option(
    "--output-prefix",
    help="Prefix for output file names",
    default="cdap",
    show_default=True,
)
@click.option(
    "--view",
    "structures",
    multiple=True,
    type=click.Choice(["psm", "feature", "pg"], case_sensitive=False),
    help="View to write: psm, feature or pg; repeatable (default: all)",
)
@click.option(
    "--project-accession",
    help="PDC / ProteomeXchange accession (e.g. PDC000227)",
)
@click.option(
    "--sdrf-file",
    help="SDRF defining which runs form one quantification unit. Default: runs that differ only in a _fNN suffix.",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@_max_memory_option
@_max_cpus_option
@convert_resource_options
@_verbose_option
@_dataset_metadata_options
def convert_cdap_cmd(**kwargs):
    """Convert CPTAC CDAP .psm files to QPX format.

    Reads all *.psm tab-separated files in a study directory (e.g. PDC000440/)
    and writes psm.parquet, feature.parquet, and pg.parquet.

    \b
    Examples:
        # Convert a single CPTAC study
        qpxc convert cdap \\
            --psm-dir /data/CPTAC/PDC000440 \\
            --output-folder ./qpx_output/PDC000440 \\
            --project-accession PDC000440

    \b
        # Only produce PSM and Feature (skip PG)
        qpxc convert cdap \\
            --psm-dir /data/CPTAC/PDC000440 \\
            --output-folder ./qpx_output \\
            --view psm --view feature
    """
    psm_dir = kwargs["psm_dir"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"] or "cdap"
    structures = kwargs["structures"]
    project_accession = kwargs["project_accession"]
    max_memory = kwargs["max_memory"]
    max_cpus = kwargs["max_cpus"]
    verbose = kwargs["verbose"]
    metadata = kwargs["metadata"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    output_folder.mkdir(parents=True, exist_ok=True)

    from qpx.converters.cdap import CdapConverter
    from qpx.transforms.accession_normalizer import written_bare

    converter = CdapConverter(
        max_memory=max_memory,
        max_cpus=max_cpus,
    )
    views = dict.fromkeys(structures or ("psm", "feature", "pg"), True)
    # The pg view is aggregated from the feature file as written, so only the psm and pg views are written bare.
    with (
        _conversion_folder(output_folder, output_prefix, views, metadata) as folder,
        written_bare(folder, output_prefix, ("psm", "pg")),
    ):
        try:
            converter.convert(
                psm_dir=psm_dir,
                output_folder=folder,
                output_prefix=output_prefix,
                structures=list(structures) or None,
                project_accession=project_accession,
                sdrf_path=kwargs["sdrf_file"],
            )
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc
        _finish_conversion(folder, output_prefix, project_accession, metadata)

    click.echo(f"CDAP conversion complete. Output: {output_folder}")
