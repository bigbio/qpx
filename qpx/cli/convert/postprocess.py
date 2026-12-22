"""Convert CLI postprocess implementation."""

from __future__ import annotations

import hashlib
import logging
import shutil
import threading
from concurrent.futures import Future, ThreadPoolExecutor
from http.client import HTTPException
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional

import click

from qpx.core.constants import DATASET, PROVENANCE

from .options import _DatasetMetadata

logger = logging.getLogger("qpx.cli.convert")

# Options that say where or how fast a conversion ran, or that other fields already record.
_UNRECORDED_OPTIONS = frozenset(
    {
        "output_folder",
        "output_prefix",
        "verbose",
        "max_memory",
        "max_cpus",
        "temp_dir",
        "project_accession",
        "software_name",
        "software_version",
        "software_config",
        "enrich_pride",
        "compute_integrity",
    }
)
# Options whose unset value is itself a decision about the data, so it is recorded too.
_RECORDED_WHEN_UNSET = frozenset({"qvalue_threshold"})
_SDRF_OPTIONS = ("sdrf_file", "sdrf_path")
_SHA256_CHUNK_BYTES = 1024 * 1024
# The click context key of the input digests computed beside the conversion.
_INPUT_DIGESTS = "qpx.input_sha256"


def _warn(message: str) -> None:
    """Print a warning to stderr with the shared ``WARNING:`` prefix."""
    click.echo(f"WARNING: {message}", err=True)


def _log_summary(output_folder, prefix: str, summary: Future | None = None) -> None:
    """Log a conversion summary for the just-written dataset *prefix*.

    Shared by every convert subcommand. Guarded so a summary failure NEVER fails
    an otherwise-successful conversion (a warning is logged instead). *summary*
    is the summary :func:`_start_summary` is computing, if any.
    """
    from qpx.converters.summary import log_conversion_summary

    log_conversion_summary(output_folder, logger=logger, summary=summary, file_prefix=prefix)


def _start_summary(output_folder, prefix: str) -> Future:
    """Compute the conversion summary of the dataset *prefix* on a thread of its own; it reads only the Parquet views."""
    from qpx.converters.summary import conversion_summary

    pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix="qpx-summary")
    summary = pool.submit(conversion_summary, output_folder, prefix)
    pool.shutdown(wait=False)
    return summary


def _write_mudata(output_folder: Path, prefix: str) -> None:
    """Write the dataset's MuData view after a conversion.

    Uses qpx's own writer, which refuses a MuData missing a required
    quantification modality rather than writing a partial view, and is
    best-effort: the parquet views are the dataset's source of truth, so a view
    that cannot be built is reported and the conversion still succeeds, unless
    it ran out of memory.
    """
    from qpx.mudata import write_dataset_mudata

    written = write_dataset_mudata(Path(output_folder), prefix)
    if written is None:
        _warn("no MuData view was written (see the log); the Parquet views are complete")
    else:
        click.echo(f"MuData view: {written.name}")


def _annotate_protein_properties(output_folder: Path, fasta: Optional[Path], prefix: Optional[str] = None) -> None:
    """Fill null protein properties from an optional FASTA after a conversion.

    The conversion has already succeeded, so a dataset this step cannot handle
    (e.g. partitioned views) is reported and left as converted rather than failed.
    """
    if fasta is None:
        return
    from qpx.cli.transform.protein_properties import annotate_dataset_protein_properties

    click.echo(f"Filling protein properties from {fasta.name}")
    try:
        annotate_dataset_protein_properties(Path(output_folder), fasta, in_place=True, prefix=prefix)
    except click.ClickException as exc:
        _warn(f"protein properties from FASTA skipped: {exc.format_message()}")


def _normalize_accessions(output_folder: Path, prefix: str) -> None:
    """Store every protein as its bare accession (``sp|P04114|APOB_HUMAN`` -> ``P04114``); entry
    names stay in ``pg_names``."""
    from qpx.transforms.accession_normalizer import normalize_dataset_accessions

    rewritten = normalize_dataset_accessions(Path(output_folder), prefix)
    if rewritten:
        click.echo(f"Protein accessions stored as bare accessions in {rewritten} view file(s)")


def _maybe_enrich_pride(output_folder, project_accession: str | None, enrich: bool, prefix: str) -> None:
    """Optionally enrich a converted dataset with PRIDE metadata."""
    if not enrich:
        return
    if not project_accession:
        _warn("--enrich-pride requires --project-accession; skipping enrichment.")
        return
    try:
        from qpx.dataset import Dataset

        with Dataset(str(output_folder), file_prefix=prefix) as ds:
            ds.enrich_from_pride(project_accession)
        click.echo(f"Enriched dataset with PRIDE metadata for {project_accession}")
    except (OSError, HTTPException, ValueError) as exc:
        _warn(f"Could not enrich from PRIDE: {exc}")


def _apply_software(
    output_folder,
    prefix: str,
    software_name: str | None,
    software_version: str | None,
    config_json: str | None,
) -> None:
    """Record the workflow that produced the dataset in dataset and provenance parquet.

    Sets the software fields of dataset.parquet and prepends a 'workflow' step to
    provenance.parquet. Skipped with a warning when either metadata file is missing.
    """
    if not software_name:
        return
    import pandas as pd

    from qpx.converters.orchestrator import build_provenance_step
    from qpx.dataset import Dataset

    with Dataset(str(output_folder), file_prefix=prefix) as ds:
        if ds.dataset_meta is None or ds.provenance is None:
            _warn("no dataset/provenance metadata found; --software-name skipped")
            return
        record = ds.dataset_meta.to_df().iloc[0].to_dict()
        record["software_name"] = software_name
        record["software_version"] = software_version
        ds.save_structure([record], "dataset", prefix=prefix)

        workflow = build_provenance_step(
            step_category="workflow",
            step_name="pipeline_execution",
            tool_name=software_name,
            tool_version=software_version,
            config=config_json,
        )
        frame = pd.concat([pd.DataFrame([workflow]), ds.provenance.to_df()], ignore_index=True)
        frame["step_order"] = range(1, len(frame) + 1)
        ds.save_structure(frame, "provenance", prefix=prefix)


def _file_sha256(path: Path) -> str:
    """Return the SHA-256 hex digest of a file, read in chunks."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while chunk := handle.read(_SHA256_CHUNK_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def _input_files(ctx: click.Context) -> list[Path]:
    """The files of the path options whose SHA-256 :func:`_effective_parameters` records."""
    files = []
    for option in ctx.command.params:
        value = ctx.params.get(option.name)
        if option.name in _UNRECORDED_OPTIONS or value in (None, ()) or not isinstance(option.type, click.Path):
            continue
        files.extend(path for path in map(Path, value if isinstance(value, (list, tuple)) else [value]) if path.is_file())
    return files


def _start_input_digests(ctx: click.Context) -> None:
    """Hash the input files of the command of *ctx* on a thread while it converts.

    The thread does not keep a failed command from exiting.
    """
    digests = {path: Future() for path in _input_files(ctx)}
    ctx.meta[_INPUT_DIGESTS] = digests

    def hash_files() -> None:
        for path, digest in digests.items():
            try:
                digest.set_result(_file_sha256(path))
            except Exception as error:  # pylint: disable=broad-exception-caught
                # Raised where the digest is read, as it would be without the thread.
                digest.set_exception(error)

    threading.Thread(target=hash_files, name="qpx-sha256", daemon=True).start()


def _path_option_parameters(name: str, values: list, started: dict[Path, Future]) -> list[dict]:
    """Describe the input paths of one option by file name and, for files, SHA-256; *started* are digests computing."""
    paths = [Path(value) for value in values]
    parameters = [{"key": name, "value": "; ".join(path.name for path in paths)}]
    digests = [started[path].result() if path in started else _file_sha256(path) for path in paths if path.is_file()]
    if digests:
        parameters.append({"key": f"{name}_sha256", "value": "; ".join(digests)})
    return parameters


_RECORDED_DEPENDENCIES = ("duckdb", "pyarrow")


def _effective_parameters(ctx: click.Context) -> list[dict]:
    """Return the provenance parameters of the options a command ran with, defaults included."""
    parameters: list[dict] = []
    for option in ctx.command.params:
        name = option.name
        value = ctx.params.get(name)
        if name in _UNRECORDED_OPTIONS or (value in (None, ()) and name not in _RECORDED_WHEN_UNSET):
            continue
        values = list(value) if isinstance(value, (list, tuple)) else [value]
        if isinstance(option.type, click.Path):
            parameters.extend(_path_option_parameters(name, values, ctx.meta.get(_INPUT_DIGESTS, {})))
        else:
            rendered = "none" if value is None else "; ".join(str(item) for item in values)
            parameters.append({"key": name, "value": rendered})
    return parameters


def _record_conversion_options(output_folder: Path, prefix: str) -> None:
    """Add the effective options and input checksums of this command to its ``format_conversion`` step."""
    from qpx._version import __version__
    from qpx.converters.orchestrator import build_provenance_step
    from qpx.dataset import Dataset

    ctx = click.get_current_context()
    with Dataset(str(output_folder), structures=["provenance"], file_prefix=prefix) as ds:
        steps = ds.provenance.to_arrow().to_pylist() if ds.provenance is not None else []
        conversion = next((step for step in reversed(steps) if step["step_category"] == "format_conversion"), None)
        if conversion is None:
            views = [view for view in Dataset.structure_names() if (output_folder / f"{prefix}.{view}.parquet").is_file()]
            conversion = build_provenance_step(
                step_category="format_conversion",
                step_name="qpx_conversion",
                tool_name="qpx",
                tool_version=__version__,
                output_views=[view for view in views if view not in (DATASET, PROVENANCE)],
                step_order=len(steps) + 1,
            )
            steps.append(conversion)
        recorded = {parameter["key"]: parameter for parameter in conversion["parameters"] or []}
        recorded.update({parameter["key"]: parameter for parameter in _effective_parameters(ctx)})
        recorded.update(
            {f"dependency_{name}": {"key": f"dependency_{name}", "value": version(name)} for name in _RECORDED_DEPENDENCIES}
        )
        conversion["parameters"] = list(recorded.values())
        ds.save_structure(steps, "provenance", prefix=prefix)


def _given_sdrf() -> Path | None:
    """The SDRF this command was given."""
    params = click.get_current_context().params
    return next((params[name] for name in _SDRF_OPTIONS if params.get(name) is not None), None)


def _preserve_sdrf(folder: Path, prefix: str) -> None:
    """Keep the SDRF this command was given next to the views in *folder* as ``{prefix}.sdrf.tsv``.

    An SDRF that is this file of the output folder stays as it is.
    """
    source = _given_sdrf()
    if source is None:
        return
    name = f"{prefix}.sdrf.tsv"
    kept = Path(click.get_current_context().params["output_folder"]) / name
    if not (kept.exists() and kept.samefile(source)):
        with TemporaryDirectory(prefix=".sdrf-", dir=folder) as temporary:
            # Moved into place as a view is: a failed copy leaves the file there, and a link is replaced, not what it names.
            copy = Path(temporary) / "copy"
            shutil.copyfile(source, copy)
            copy.replace(Path(folder) / name)


def _describe_in_dataset(path: Path, view: str) -> None:
    """Describe a view file written into a dataset, beside its ontology view, as a conversion would.

    Gives the view its ontology rows and a provenance step, and records an existing integrity
    record again. A standalone file, with no ontology view beside it, is left as written.
    """
    from qpx.converters.ontology_util import write_view_ontology

    folder, prefix = path.parent, path.name.removesuffix(f".{view}.parquet")
    if prefix == path.name:
        if any(folder.glob("*.ontology.parquet")):
            _warn(f"{path.name} is not named <prefix>.{view}.parquet, so the dataset in {folder} does not describe it")
        return
    ontology = folder / f"{prefix}.ontology.parquet"
    if not ontology.is_file():
        return
    write_view_ontology(folder, prefix, {view: path}, ontology)
    _record_view_step(folder, prefix, view)
    _refresh_recorded_integrity(folder, prefix)


def _record_view_step(output_folder: Path, prefix: str, view: str) -> None:
    """Add this command to the dataset's provenance as the conversion step that wrote ``view``, replacing an earlier run."""
    from qpx._version import __version__
    from qpx.converters.orchestrator import build_provenance_step
    from qpx.dataset import Dataset

    ctx = click.get_current_context()
    step_name = f"{ctx.command.name.replace('-', '_')}_to_qpx"
    with Dataset(str(output_folder), file_prefix=prefix) as ds:
        if ds.provenance is None:
            return
        steps = [step for step in ds.provenance.to_arrow().to_pylist() if step["step_name"] != step_name]
        parameters = _effective_parameters(ctx) + [
            {"key": f"dependency_{name}", "value": version(name)} for name in _RECORDED_DEPENDENCIES
        ]
        steps.append(
            build_provenance_step(
                step_category="format_conversion",
                step_name=step_name,
                tool_name="qpx",
                tool_version=__version__,
                parameters=parameters,
                output_views=[view],
                step_order=max((step["step_order"] for step in steps), default=0) + 1,
            )
        )
        ds.save_structure(steps, "provenance", prefix=prefix)


def _refresh_recorded_integrity(output_folder: Path, prefix: str) -> None:
    """Record the integrity of the output folder again when its dataset parquet already holds a record."""
    from qpx.dataset import Dataset

    with Dataset(str(output_folder), file_prefix=prefix) as ds:
        meta = ds.dataset_meta.to_df() if ds.dataset_meta is not None else None
    record = meta.iloc[0].to_dict() if meta is not None and not meta.empty else {}
    if any(isinstance(record.get(field), dict) for field in ("file_checksums", "file_row_counts", "file_sizes_bytes")):
        _maybe_compute_integrity(output_folder, prefix, True)


def _maybe_compute_integrity(output_folder, prefix: str, enabled: bool) -> None:
    """Record checksums, row counts and sizes of the output folder in dataset parquet.

    Call this after the last file write of a conversion, so the record covers every Parquet and h5ad file.
    """
    if not enabled:
        return
    from qpx.dataset import Dataset

    with Dataset(str(output_folder), file_prefix=prefix) as ds:
        if ds.dataset_meta is None:
            _warn("no dataset.parquet found; --compute-integrity skipped")
            return
        integrity = ds.compute_integrity()
        record = ds.dataset_meta.to_df().iloc[0].to_dict()
        record.update(integrity)
        ds.save_structure([record], "dataset", prefix=prefix)
    click.echo(f"Integrity recorded for {integrity['total_structures']} files")


def _finish_conversion(
    output_folder: Path,
    prefix: str,
    project_accession: str | None,
    metadata: _DatasetMetadata,
    *,
    fasta: Path | None = None,
    mudata: bool = False,
    written: bool = True,
) -> None:
    """Run the post-conversion steps shared by the convert commands, in order, in the folder the conversion wrote to.

    Steps that add to the dataset run only when ``written`` is true. The integrity record, which covers
    the whole output folder, is left to the end of ``_conversion_folder``.
    """
    if written:
        _preserve_sdrf(output_folder, prefix)
        _record_conversion_options(output_folder, prefix)
        _annotate_protein_properties(output_folder, fasta, prefix)
        _normalize_accessions(output_folder, prefix)
        _apply_software(output_folder, prefix, metadata.software_name, metadata.software_version, metadata.config_json)
        _maybe_enrich_pride(output_folder, project_accession, metadata.enrich_pride, prefix)
    summary = None
    if mudata and written:
        # The MuData view writes no Parquet view, so the summary is computed beside it.
        summary = _start_summary(output_folder, prefix)
        _write_mudata(output_folder, prefix)
    _log_summary(output_folder, prefix, summary)
