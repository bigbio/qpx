"""The run names of older files, brought to one spelling across the views of a dataset."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Iterator

import pyarrow.parquet as pq

from qpx.core.engine import create_connection
from qpx.core.files import run_file_stem
from qpx.core.sql import sql_build, validate_identifier
from qpx.dataset import Dataset
from qpx.transforms.relayout import _quoted

logger = logging.getLogger(__name__)

# Run names old converters spelled apart from run.parquet: with the suffix of a quantms idXML, without the
# dissociation suffix of a dataset split by it, or without a "%".
_IDXML_RUN_SUFFIX = "_consensus_fdr_filter.idXML"
_SPLIT_RUN_SUFFIXES = ("_CID", "_HCD")
_RUN_NAMES_SQL = "SELECT DISTINCT $column FROM read_parquet($source)"


def _files(folder: Path, view: str) -> Iterator[Path]:
    return folder.glob(f"*{Dataset.writer_for(view)[1]}")


def _listed_runs(source: Path) -> set[str]:
    """The runs that the rows of a feature or psm *source* name."""
    column = "reference_file_name" if "reference_file_name" in pq.read_schema(source).names else "run_file_name"
    sql = sql_build(_RUN_NAMES_SQL, column=validate_identifier(column), source=_quoted(source))
    with create_connection() as con:
        return {name for (name,) in con.sql(sql).fetchall()} - {None}


def _file_stem(row: dict) -> str | None:
    """The name of the data file of a run.parquet *row*, or None for a run of several files, which holds a label twice."""
    labels = [sample["label"] for sample in row.get("samples") or []]
    return run_file_stem(row.get("file_name") or "") if len(labels) == len(set(labels)) else None


def _run_names(folder: Path) -> dict[str, str]:
    """The runs of run.parquet, each with the name it takes: that of its data file, where the features or PSMs have this one.

    QPX 1.0 cut the name of a data file at its first dot in run.parquet, which made one run of files that differ after it,
    and versions before 1.4.0 kept a suffix there, such as ``.d.zip`` or ``.wiff2``. A run without features and PSMs
    follows the others.
    """
    rows = [row for path in _files(folder, "run") for row in pq.read_table(path).to_pylist()]
    names = {row["run_file_name"]: row["run_file_name"] for row in rows}
    stems = {row["run_file_name"]: _file_stem(row) for row in rows}
    stems = {run: stem for run, stem in stems.items() if stem and stem not in names}
    if stems:
        listed = set().union(*map(_listed_runs, [*_files(folder, "feature"), *_files(folder, "psm")]))
        if listed & set(stems.values()):
            names |= {run: stem for run, stem in stems.items() if run not in listed}
    return names


def _old_spellings(run: str) -> set[str]:
    """The spellings of *run* that old converters wrote in psm files."""
    return {run + _IDXML_RUN_SUFFIX, run.replace("%", ""), *(run.removesuffix(s) for s in _SPLIT_RUN_SUFFIXES)} - {run}


def run_spellings(view: str, source: Path) -> dict[str, str]:
    """The names that runs of a run or psm *source* take, by those they have.

    A psm run that run.parquet lacks takes its spelling there, when each such name matches one run. A matched run the
    file names already would merge two runs, so then no name is respelled.
    """
    names = _run_names(source.parent) if view in ("run", "psm") else {}
    if view == "run" or not names:
        return names
    runs = set(names.values())
    listed = _listed_runs(source)
    missing = listed - runs
    if not missing:
        return {}
    matches: dict[str, set[str]] = {}
    for run in runs:
        for spelling in _old_spellings(run):
            matches.setdefault(spelling, set()).add(run)
    spellings = {name: next(iter(matches[name])) for name in missing if len(matches.get(name, ())) == 1}
    if len(spellings) < len(missing) or len(set(spellings.values())) < len(spellings) or set(spellings.values()) & listed:
        logger.warning("%d run_file_name values of %s are not in run.parquet", len(missing), source.name)
        return {}
    logger.warning("Respelling %d run_file_name values of %s as run.parquet does", len(spellings), source.name)
    return spellings


def respell_runs(pairs: list[tuple[dict, dict]], spellings: dict[str, str]) -> None:
    """Give the migrated row of each of *pairs* the names of *spellings*; a run view has the name as its accession too."""
    if not spellings:
        return
    for _, row in pairs:
        for column in ("run_file_name", "run_accession"):
            if row.get(column) in spellings:
                row[column] = spellings[row[column]]
