"""The run names of older files, brought to one spelling across the views of a dataset."""

from __future__ import annotations

import logging
from collections import Counter
from pathlib import Path
from typing import Iterable, Iterator

import pyarrow.parquet as pq

from qpx.core.engine import create_connection
from qpx.core.files import run_file_stem
from qpx.core.sql import sql_build
from qpx.dataset import Dataset
from qpx.transforms.relayout import _quoted

logger = logging.getLogger(__name__)

# Run names old converters spelled apart from run.parquet: with the suffix of a quantms idXML, without the
# dissociation suffix of a dataset split by it, or without a "%".
_IDXML_RUN_SUFFIX = "_consensus_fdr_filter.idXML"
_SPLIT_RUN_SUFFIXES = ("_CID", "_HCD")
_RUN_NAMES_SQL = "SELECT DISTINCT $column FROM read_parquet($source)"
# The columns that name the runs of a view; the last one is that of the raw MSNet psm files.
_RUN_COLUMNS = {
    "run_file_name": "run_file_name",
    "grouped_runs": "unnest(grouped_runs)",
    "reference_file_name": "reference_file_name",
}


def _files(folder: Path, views: Iterable[str]) -> Iterator[Path]:
    return (path for view in views for path in folder.glob(f"*{Dataset.writer_for(view)[1]}"))


def _listed_runs(sources: Iterable[Path]) -> set[str]:
    """The runs that the rows of the view files *sources* name."""
    listed = set()
    with create_connection() as con:
        for source in sources:
            for name in _RUN_COLUMNS.keys() & set(pq.read_schema(source).names):
                sql = sql_build(_RUN_NAMES_SQL, column=_RUN_COLUMNS[name], source=_quoted(source))
                listed.update(run for (run,) in con.sql(sql).fetchall())
    return listed - {None}


def _file_stem(row: dict) -> str | None:
    """The name of the data file of a run.parquet *row*, or None for a run of several files, which holds a label twice."""
    labels = [sample["label"] for sample in row.get("samples") or []]
    return run_file_stem(row.get("file_name") or "") if len(labels) == len(set(labels)) else None


def _data_file_names(folder: Path) -> dict[str, str]:
    """The runs of run.parquet, each with the name of its data file, or its own if it has none or several."""
    rows = (row for path in _files(folder, ["run"]) for row in pq.read_table(path).to_pylist())
    return {row["run_file_name"]: _file_stem(row) or row["run_file_name"] for row in rows}


def _run_names(folder: Path) -> dict[str, str]:
    """The runs of run.parquet, each with the name it takes: that of its data file, where the other views have this one.

    QPX 1.0 cut the name of a data file at its first dot in run.parquet, which made one run of files that differ after it,
    and versions before 1.4.0 kept a suffix there, such as ``.d.zip`` or ``.wiff2``. A run without rows in the other views
    follows the others. Runs that would take one name, such as those of a file split by dissociation method, keep theirs.
    """
    stems = _data_file_names(folder)
    names = {run: run for run in stems}
    if stems == names:
        return names
    listed = _listed_runs(_files(folder, set(Dataset.structure_names()) - {"run"}))
    claims = Counter([*names, *(stem for run, stem in stems.items() if stem != run)])
    moved = {run: stem for run, stem in stems.items() if stem != run and run not in listed}
    if shared := sorted(stem for stem in listed & set(moved.values()) if claims[stem] > 1):
        logger.warning(
            "The rows of %s can be of several runs in run.parquet, whose data files have that name: these runs keep theirs",
            ", ".join(shared),
        )
    unique = {run: stem for run, stem in moved.items() if claims[stem] == 1}
    return names | unique if listed & set(unique.values()) else names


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
    listed = _listed_runs([source])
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
