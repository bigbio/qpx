"""Convert CLI diann implementation."""

from __future__ import annotations

import logging
from pathlib import Path

import click

from qpx.cli.resources import convert_resource_options
from qpx.core.constants import FEATURE, FRAGMENT, MZ, PEPMAP, PG, PROTEIN, RUN, SAMPLE

from .options import (
    _dataset_metadata_options,
    _fasta_option,
    _max_cpus_option,
    _max_memory_option,
    _mudata_option,
    _output_folder_option,
    _output_prefix_option,
    _project_accession_option,
    _verbose_option,
)
from .output import _conversion_folder, _refuse_to_replace
from .postprocess import _describe_in_dataset, _finish_conversion


def _xic_extraction(options: dict):
    """The trace selection that the ``--xic-*`` options declare."""
    from qpx.writers import XicExtraction

    return XicExtraction(
        selection=options["xic_selection"],
        window=options["xic_window"],
        extraction_window_seconds=options["xic_extraction_window_seconds"],
        qvalue_threshold=options["xic_qvalue_threshold"],
    )


def _require_label_free(report_path: Path) -> None:
    """Refuse a plexDIA report without --sdrf-file: only the SDRF labels resolve its channels to samples.

    DIA-NN names a channel on every row of a plexDIA report and on none of a label-free
    one, so the first row tells them apart.
    """
    from qpx.core.engine import scratch_connection
    from qpx.core.sql import escape_path, sql_build

    if report_path.suffix == ".parquet":
        query = "SELECT * FROM read_parquet('$path') LIMIT 1"
    else:
        query = "SELECT * FROM read_csv_auto('$path', delim='\t', header=true) LIMIT 1"
    conn = scratch_connection()
    try:
        cursor = conn.execute(sql_build(query, path=escape_path(str(report_path))))
        columns = [column[0] for column in cursor.description]
        row = cursor.fetchone()
    finally:
        conn.close()
    channel = next((column for column in ("Channel", "Label") if column in columns), None)
    value = row[columns.index(channel)] if channel and row is not None else None
    if value is not None and str(value).strip():
        raise click.UsageError(f"--sdrf-file is required for a plexDIA report: its {channel} column names the channels")


def _write_diann_views(converter, options: dict, output_folder: Path, prefix: str) -> None:
    """Write DIA-NN data views and their metadata to *output_folder* in conversion order."""
    output_prefix = options["output_prefix"]
    mzml_info_folder = options["mzml_info_folder"]
    qvalue_threshold = options["qvalue_threshold"]
    pg_matrix_path = options["pg_matrix_path"]
    project_accession = options["project_accession"]
    converter.convert_features_and_pg(
        mzml_info_folder=mzml_info_folder,
        qvalue_threshold=qvalue_threshold,
        output_folder=output_folder,
        output_prefix=output_prefix,
        fragments=options["fragments"],
        pg_matrix_path=pg_matrix_path,
    )

    converter.convert_mz(
        mzml_statistics_folder=mzml_info_folder,
        output_folder=output_folder,
        output_prefix=output_prefix,
        feature_parquet=output_folder / f"{prefix}.feature.parquet",
    )
    converter.convert_sdrf(output_folder=output_folder, prefix=prefix)
    converter.write_ontology(output_folder, prefix=prefix)
    converter.write_provenance(output_folder, prefix=prefix)
    converter.write_dataset(output_folder, prefix=prefix, project_accession=project_accession)


@click.command("diann")
@click.option(
    "--report-path",
    help="DIA-NN report file path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--sdrf-file",
    help=(
        "SDRF metadata file (optional for a label-free report, required for a plexDIA one). "
        "It gives the sample and run views, the channels' samples and the enzyme of missed_cleavages."
    ),
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--mzml-info-folder",
    help=(
        "Folder containing mzML info files, which give the features their scans (left empty without it). "
        "Its *_ms2_info.parquet files, when present, also produce the mz view of the feature-matched MS2 spectra."
    ),
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@click.option(
    "--qvalue-threshold",
    help=(
        "Optional q-value threshold. Unset (the default) converts the DIA-NN "
        "report as reported — no filtering — since DIA-NN already FDR-filters its "
        "main report and every per-row q-value column is carried through for "
        "downstream filtering. When given, the feature and pg views keep only precursors "
        "with Q.Value below it; protein-group q-values are carried, not filtered."
    ),
    default=None,
    type=float,
)
@_output_folder_option
@click.option(
    "--fragments",
    is_flag=True,
    help="Also write the fragment view, from Fragment.Quant.* (1.x) or Fr.N.* (2.x --export-quant)",
)
@_output_prefix_option
@click.option(
    "--pg-matrix-path",
    help=(
        "DIA-NN protein-group matrix (optional). The pg view comes from the report; the matrix fills "
        "a label-free group's MaxLFQ when the report lacks it."
    ),
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@_max_memory_option
@_max_cpus_option
@convert_resource_options
@_project_accession_option
@click.option(
    "--diann-log",
    help="DIA-NN summary log file (version auto-detected from first line)",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@_fasta_option
@_mudata_option
@_verbose_option
@_dataset_metadata_options
def convert_diann_cmd(**kwargs):
    """Convert DIA-NN report to QPX format.

    Reads a DIA-NN report.tsv file and converts its precursor and protein-group
    quantification data into QPX Parquet format. Without --sdrf-file, a label-free
    report converts to every view but sample and run, with missed_cleavages null;
    a plexDIA report needs the SDRF.

    \b
    Examples:
        # Feature and protein-group conversion
        qpxc convert diann \\
            --report-path report.tsv \\
            --sdrf-file data.sdrf.tsv \\
            --mzml-info-folder ./mzml_info \\
            --output-folder ./qpx_output

    \b
        # With the protein-group matrix
        qpxc convert diann \\
            --report-path report.tsv \\
            --sdrf-file data.sdrf.tsv \\
            --mzml-info-folder ./mzml_info \\
            --pg-matrix-path report.pg_matrix.tsv \\
            --output-folder ./qpx_output

    \b
    Add the traces of DIA-NN --xic to the same dataset with qpxc convert diann-xic.
    """
    report_path = kwargs["report_path"]
    sdrf_file = kwargs["sdrf_file"]
    output_folder = kwargs["output_folder"]
    output_prefix = kwargs["output_prefix"]
    mzml_info_folder = kwargs["mzml_info_folder"]
    max_memory = kwargs["max_memory"]
    max_cpus = kwargs["max_cpus"]
    project_accession = kwargs["project_accession"]
    diann_log = kwargs["diann_log"]
    fasta = kwargs["fasta"]
    mudata = kwargs["mudata"]
    verbose = kwargs["verbose"]
    metadata = kwargs["metadata"]

    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    if sdrf_file is None:
        _require_label_free(report_path)
    output_folder.mkdir(parents=True, exist_ok=True)
    prefix = output_prefix or "diann"

    from qpx.converters.diann import DiaNNConverter
    from qpx.converters.diann.mz_adapter import ms2_info_files
    from qpx.transforms.accession_normalizer import ACCESSION_VIEWS, written_bare

    converter = DiaNNConverter(
        report_path=report_path,
        sdrf_path=sdrf_file,
        max_memory=max_memory,
        max_cpus=max_cpus,
        diann_log=str(diann_log) if diann_log else None,
    )
    views = {
        **dict.fromkeys((FEATURE, PEPMAP, PG), True),
        FRAGMENT: kwargs["fragments"],
        MZ: mzml_info_folder and ms2_info_files(mzml_info_folder),
        SAMPLE: sdrf_file,
        RUN: sdrf_file,
        PROTEIN: fasta,
    }
    # A FASTA fills protein properties from the accessions as converted, before they are normalized.
    with (
        _conversion_folder(output_folder, prefix, views, metadata) as folder,
        written_bare(folder, prefix, () if fasta else ACCESSION_VIEWS),
    ):
        _write_diann_views(converter, kwargs, folder, prefix)
        _finish_conversion(folder, prefix, project_accession, metadata, fasta=fasta, mudata=mudata)

    click.echo(f"DIA-NN conversion complete. Output: {output_folder}")


@click.command("diann-xic")
@click.option(
    "--xic-folder",
    help="Folder containing DIA-NN *.xic.parquet exports (one per run)",
    required=True,
    type=click.Path(exists=True, file_okay=False, path_type=Path),
)
@click.option(
    "--label",
    default="LFQ",
    show_default=True,
    help="Channel label written for every trace",
)
@click.option(
    "--xic-selection",
    help="What the XIC export contains: targets, targets_and_decoys or all.",
    type=click.Choice(["targets", "targets_and_decoys", "all"], case_sensitive=False),
    default="targets",
    show_default=True,
)
@click.option(
    "--xic-window",
    help="Whether the XIC traces cover only the apex region or the full extraction window.",
    type=click.Choice(["apex", "full"], case_sensitive=False),
    default="apex",
    show_default=True,
)
@click.option(
    "--xic-extraction-window-seconds",
    help="XIC extraction-window width in seconds, stored in the file footer when known.",
    type=float,
)
@click.option(
    "--xic-qvalue-threshold",
    help="Q-value threshold used to select the exported XIC precursors, stored in the footer.",
    type=float,
)
@_output_folder_option
@_output_prefix_option
@_max_memory_option
@_max_cpus_option
@convert_resource_options(estimates=False)
@_verbose_option
def convert_diann_xic_cmd(**options):
    """Merge DIA-NN XIC exports into one QPX xic view.

    DIA-NN writes one ``*.xic.parquet`` per run when ``--xic`` is enabled.
    This command merges them into a single dataset-level
    ``{PREFIX}.xic.parquet``, with ``run_file_name`` distinguishing the runs.
    Written into a dataset, beside its ontology view, it adds the xic rows to
    that view, a conversion step to its provenance, and records an existing
    integrity record again. Without --output-prefix both commands use the
    prefix diann, so the traces join the dataset convert diann wrote.

    \b
    Example:
        qpxc convert diann \\
            --report-path report.tsv \\
            --sdrf-file data.sdrf.tsv \\
            --output-folder ./qpx_output
        qpxc convert diann-xic \\
            --xic-folder ./diann_xic \\
            --output-folder ./qpx_output
    """
    if options["verbose"]:
        logging.getLogger().setLevel(logging.DEBUG)

    xic_files = sorted(Path(options["xic_folder"]).glob("*.xic.parquet"))
    if not xic_files:
        raise click.ClickException(f"No *.xic.parquet files found in {options['xic_folder']}")

    output_folder = options["output_folder"]
    output_folder.mkdir(parents=True, exist_ok=True)
    prefix = options["output_prefix"] or "diann"
    output = output_folder / f"{prefix}.xic.parquet"
    # DIA-NN names the export of a run as QPX names the view of a dataset.
    _refuse_to_replace([output], xic_files)

    from qpx.converters.diann.xic_adapter import convert_diann_xic

    traces = convert_diann_xic(xic_files, output, label=options["label"], extraction=_xic_extraction(options))
    _describe_in_dataset(output, "xic")
    click.echo(f"XIC conversion complete: {traces} traces from {len(xic_files)} run(s). Output: {output}")
