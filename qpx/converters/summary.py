"""Conversion summary — a concise report of a produced QPX dataset.

Emitted at the end of every ``qpxc convert <tool>`` run so the operator sees, at
a glance, what the conversion produced: row counts for the PSM / feature / pg
views and the number of distinct peptidoforms (and, when cheap, proteins and
genes). The counts of features that link to pg rows and PSMs are left to
:meth:`qpx.dataset.Dataset.feature_link_diagnostics`, from which ``qpxc validate
--semantic`` warns when few features link to a pg row: the softlink join they
take was most of the summary's time.

Everything is computed with DuckDB ``COUNT`` / ``COUNT(DISTINCT ...)`` over the
registered views (fast, and identical on the local and S3 read paths); whole
tables are never pulled into Python. Each metric is guarded for the view being
absent, since a conversion may produce only some structures.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from concurrent.futures import Future

    from qpx.dataset import Dataset

_log = logging.getLogger(__name__)


def _scalar(dataset: Dataset, sql: str) -> int | None:
    """Run a scalar aggregate query, returning ``None`` on any failure.

    Used so a single missing/renamed column (e.g. ``gg_accessions`` on an older
    file) degrades that one metric to ``None`` instead of aborting the summary.
    """
    try:
        row = dataset.sql(sql).fetchall()[0]
    except Exception as exc:  # noqa: BLE001 - a summary must never raise  # pylint: disable=broad-exception-caught
        _log.debug("conversion summary metric failed for %r: %s", sql, exc)
        return None
    return int(row[0])


def conversion_summary(dataset: Dataset | str | Path, file_prefix: str | None = None) -> dict:
    """Compute a conversion summary for a QPX dataset.

    Parameters
    ----------
    dataset:
        An open :class:`~qpx.dataset.Dataset`, or a path (local folder or
        ``s3://`` prefix) that is opened for the duration of the summary.
    file_prefix:
        The dataset of a path that holds several, by the prefix of its files.

    Returns
    -------
    dict
        Keys (any may be ``None`` when the backing view/column is absent):
        ``accession``, ``n_psms``, ``n_features``, ``n_protein_groups``,
        ``n_peptidoforms``, ``n_proteins``, ``n_genes``, ``n_xic_traces``, ``n_prsms`` and
        ``n_proteoform_compositions``. ``n_protein_groups`` counts the pg rows: a group
        has one per label and quantification unit.
    """
    ds, opened = _as_dataset(dataset, file_prefix)
    try:
        return _collect(ds)
    finally:
        if opened:
            ds.close()


# The views the summary reads, the only ones it registers of a path.
_SUMMARY_STRUCTURES = ["dataset", "psm", "feature", "pg", "xic", "prsm", "proteoform_composition"]


def _as_dataset(dataset: Dataset | str | Path, file_prefix: str | None = None):
    """Return ``(dataset, opened)`` — opening a path if one was given."""
    from qpx.dataset import Dataset as _Dataset

    if isinstance(dataset, (str, Path)):
        return _Dataset(dataset, structures=_SUMMARY_STRUCTURES, file_prefix=file_prefix), True
    return dataset, False


def _collect(ds: Dataset) -> dict:
    summary: dict = {
        "accession": None,
        "n_psms": None,
        "n_features": None,
        "n_protein_groups": None,
        "n_peptidoforms": None,
        "n_proteins": None,
        "n_genes": None,
        "n_xic_traces": None,
        "n_prsms": None,
        "n_proteoform_compositions": None,
    }

    if ds.dataset_meta is not None:
        rows = []
        try:
            rows = ds.sql("SELECT project_accession FROM dataset LIMIT 1").fetchall()
        except Exception as exc:  # noqa: BLE001  # pylint: disable=broad-exception-caught
            _log.debug("could not read project_accession: %s", exc)
        if rows and rows[0][0]:
            summary["accession"] = str(rows[0][0])

    if ds.psm is not None:
        summary["n_psms"] = _scalar(ds, "SELECT COUNT(*) FROM psm")
    if ds.feature is not None:
        summary["n_features"] = _scalar(ds, "SELECT COUNT(*) FROM feature")
    if ds.pg is not None:
        summary["n_protein_groups"] = _scalar(ds, "SELECT COUNT(*) FROM pg")
    if ds.xic is not None:
        summary["n_xic_traces"] = _scalar(ds, "SELECT COUNT(*) FROM xic")
    if ds.prsm is not None:
        summary["n_prsms"] = _scalar(ds, "SELECT COUNT(*) FROM prsm")
    if ds.proteoform_composition is not None:
        summary["n_proteoform_compositions"] = _scalar(ds, "SELECT COUNT(*) FROM proteoform_composition")

    # Peptidoforms: distinct across feature, falling back to psm.
    if ds.feature is not None:
        summary["n_peptidoforms"] = _scalar(ds, "SELECT COUNT(DISTINCT peptidoform) FROM feature")
    elif ds.psm is not None:
        summary["n_peptidoforms"] = _scalar(ds, "SELECT COUNT(DISTINCT peptidoform) FROM psm")

    # Proteins / genes: distinct accessions unnested from the pg membership lists.
    if ds.pg is not None:
        summary["n_proteins"] = _scalar(
            ds,
            "SELECT COUNT(DISTINCT acc) FROM (SELECT UNNEST(pg_accessions) AS acc FROM pg)",
        )
        summary["n_genes"] = _scalar(
            ds,
            "SELECT COUNT(DISTINCT gg) FROM (SELECT UNNEST(gg_accessions) AS gg FROM pg)",
        )

    return summary


def _fmt(value: int | None) -> str:
    return f"{value:,}" if value is not None else "n/a"


def format_conversion_summary(summary: dict) -> str:
    """Render a :func:`conversion_summary` dict as a compact, aligned block."""
    accession = summary.get("accession")
    header = f"QPX conversion summary ({accession}):" if accession else "QPX conversion summary:"

    lines = [header]
    label_width = len("peptidoforms")

    def add(label: str, value: int | None) -> None:
        if value is None:
            return
        lines.append(f"  {label:<{label_width}}: {_fmt(value)}")

    add("psms", summary.get("n_psms"))
    add("features", summary.get("n_features"))
    add("pg rows", summary.get("n_protein_groups"))
    add("peptidoforms", summary.get("n_peptidoforms"))
    add("proteins", summary.get("n_proteins"))
    add("genes", summary.get("n_genes"))
    add("xic traces", summary.get("n_xic_traces"))
    add("prsms", summary.get("n_prsms"))
    add("proteoform compositions", summary.get("n_proteoform_compositions"))

    return "\n".join(lines)


def log_conversion_summary(
    output_folder: Path | str,
    logger: logging.Logger | None = None,
    summary: Future | None = None,
    file_prefix: str | None = None,
) -> None:
    """Open ``output_folder`` and log its conversion summary, that of the dataset *file_prefix* if given, at INFO.

    Wrapped so a summary failure NEVER fails an otherwise-successful conversion:
    any exception is logged as a warning and swallowed. Intended to be called by
    each ``qpxc convert`` subcommand after it writes its output folder.
    *summary* is a future of :func:`conversion_summary` for ``output_folder``
    that is already running; its result is logged instead of computing another.
    """
    log = logger or _log
    try:
        if summary is None:
            summary = conversion_summary(output_folder, file_prefix)
        else:
            summary = summary.result()
        log.info("%s", format_conversion_summary(summary))
    except Exception as exc:  # noqa: BLE001 - never break a good conversion  # pylint: disable=broad-exception-caught
        log.warning("Could not build conversion summary for %s: %s", output_folder, exc)
