"""Convert CLI mz implementation."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Optional

import click

from .options import _ms_levels, _verbose_option
from .postprocess import _describe_in_dataset


@click.command("mz")
@click.option(
    "--mzml-dir",
    help="Directory containing mzML / mzML.gz spectra files (one study)",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@click.option(
    "--output",
    "-o",
    help="Output file, <prefix>.mz.parquet to join the dataset of that prefix",
    required=True,
    type=click.Path(dir_okay=False, path_type=Path),
)
@click.option(
    "--ms-levels",
    default=None,
    callback=_ms_levels,
    help="Comma-separated MS levels to include (e.g. '2' or '1,2'). Default: all levels.",
)
@_verbose_option
def convert_mz_cmd(
    mzml_dir: Path,
    output: Path,
    ms_levels: Optional[list[int]],
    verbose: bool,
):
    """Convert a directory of mzML spectra to a QPX mz view (full spectra).

    Reads every .mzML / .mzML.gz file in --mzml-dir and writes scan-level
    spectral data (m/z and intensity arrays, precursor info) to the file
    --output names. Each spectrum carries run_file_name + scan so it can be linked
    back to PSM / feature records. Written into a dataset, beside its
    <prefix>.ontology.parquet, it adds the mz rows to that ontology view and
    records an existing integrity record again.

    \b
    Examples:
        # All MS levels (full spectra; required for quantms precursor LFQ)
        qpxc convert mz \\
            --mzml-dir /data/CPTAC/PDC000109/mzml \\
            --output ./qpx_output/PDC000109.mz.parquet

    \b
        # Only MS2 spectra
        qpxc convert mz \\
            --mzml-dir /data/CPTAC/PDC000109/mzml \\
            --output ./PDC000109.mz.parquet \\
            --ms-levels 2
    """
    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    output.parent.mkdir(parents=True, exist_ok=True)

    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    mapper = SpectraMappingTransform(mzml_directory=mzml_dir)
    try:
        mapper.write_mz_parquet_from_dir(output, ms_levels=ms_levels)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    _describe_in_dataset(output, "mz")

    click.echo(f"mz conversion complete. Output: {output}")
