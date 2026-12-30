"""What the Proteome Discoverer exports share: modifications, accessions, files and the PSM table."""

from __future__ import annotations

import re
from abc import ABC
from functools import lru_cache
from pathlib import Path, PureWindowsPath

import numpy as np
import pyarrow as pa

from qpx.converters.base import BaseConverter, resolve_columns
from qpx.converters.columnar import by_distinct, entry_lists, taken
from qpx.converters.mappings import get_field_mappings
from qpx.converters.ptm import build_proforma, from_proforma, modification_tag, position_site
from qpx.core.files import RUN_FILE_SUFFIX_PATTERN, run_file_stem
from qpx.core.lazy_pandas import pd
from qpx.core.sql import escape_path, sql_build, validate_identifier

PSM_MAP = get_field_mappings("proteome_discoverer", "psm")

_MOD_TOKEN = re.compile(r"^(?:(N-Term)|(C-Term)|[A-Z](\d+))(?:\(Prot\))?\((.+)\)$")
_LIST_SEPARATOR = re.compile(r"\s*;\s*")


def split_accessions(text: object) -> list[str]:
    """The accessions of a ``;``-separated cell, empty for a missing one."""
    if not isinstance(text, str):
        return []
    return [accession for accession in _LIST_SEPARATOR.split(text.strip()) if accession]


@lru_cache(maxsize=100_000)
def peptide_identity(sequence: str, modifications: str) -> tuple[str, list[dict] | None]:
    """Peptidoform and modifications from PD's ``N-Term(TMTpro); T4(Phospho)``."""
    mods = []
    for token in split_accessions(modifications):
        match = _MOD_TOKEN.match(token)
        if match is None:
            raise ValueError(f"Unreadable Proteome Discoverer modification {token!r} on {sequence}")
        n_term, c_term, residue_position, name = match.groups()
        position = 0 if n_term else len(sequence) + 1 if c_term else int(residue_position)
        residue, terminus = position_site(sequence, position)
        mods.append((position, modification_tag(name, residue, terminus)))
    return from_proforma(build_proforma(sequence, mods), sequence, meta=None)


def runs_by_file_id(input_files_path: str | Path) -> dict[str, str]:
    """File ID (``F16.1``) -> run from an ``InputFiles`` export, whose names are Windows paths."""
    files = pd.read_csv(input_files_path, sep="\t", dtype=str)
    id_column = "Study File ID" if "Study File ID" in files.columns else "File ID"
    if id_column not in files.columns or "File Name" not in files.columns:
        raise ValueError(f"{input_files_path} has no 'File ID' and 'File Name' columns of an InputFiles export")
    return {file_id: run_file_stem(PureWindowsPath(name).name) for file_id, name in zip(files[id_column], files["File Name"])}


class PdPsmTable(BaseConverter, ABC):
    """The PSM export in DuckDB, with the columns the views need under one spelling."""

    _resolved: dict[str, str] = {}

    def load_psms(self, path: str, runs: dict[str, str] | None) -> None:
        """Load ``PSMs.txt``; a run comes from ``Spectrum File``, else from *runs* by ``File ID``."""
        self._conn.execute(
            sql_build(
                """CREATE TABLE _pd_raw AS SELECT * FROM read_csv('$path', delim='\t', header=true,
                    quote='"', all_varchar=true, max_line_size=20000000, parallel=false)""",
                path=escape_path(path),
            )
        )
        columns = self.get_table_columns("_pd_raw")
        self._check_score_aliases(columns)
        self._resolved = resolve_columns(PSM_MAP, columns)
        self._conn.execute(sql_build("CREATE TABLE pd_psms AS SELECT *, $derived FROM _pd_raw", derived=self._derived(runs)))
        self._conn.execute("DROP TABLE _pd_raw")

    def _check_score_aliases(self, columns: set[str]) -> None:
        """Reject conflicting aliases in the export before either view filters its rows."""
        for sources, _, _ in _SCORES:
            if len(sources) == 1 or not columns.issuperset(sources):
                continue
            left, right = sources
            conflict = self._conn.execute(
                sql_build(
                    "SELECT $left, $right FROM _pd_raw WHERE TRY_CAST($left AS DOUBLE) <> TRY_CAST($right AS DOUBLE) LIMIT 1",
                    left=validate_identifier(left),
                    right=validate_identifier(right),
                )
            ).fetchone()
            if conflict is not None:
                raise ValueError(
                    f"Proteome Discoverer score aliases disagree: {left!r}={conflict[0]!r}, {right!r}={conflict[1]!r}"
                )

    def _column(self, field: str) -> str:
        column = self._resolved.get(field)
        if column is None:
            raise ValueError(f"The Proteome Discoverer PSM export has no column for {field}: {PSM_MAP[field]}")
        return '"' + column.replace('"', '""') + '"'

    def _optional_double(self, field: str) -> str:
        column = self._resolved.get(field)
        return f'TRY_CAST("{column}" AS DOUBLE)' if column else "CAST(NULL AS DOUBLE)"

    def _candidate_order(self) -> str:
        """Order of the hits on one spectrum: rank, q-value, absolute mass error, PEP, export row; missing last."""
        return (
            f"_rank, _qvalue NULLS LAST, abs({self._optional_double('mass_error_ppm')}) NULLS LAST, "
            f"{self._optional_double('posterior_error_probability')} NULLS LAST, _row"
        )

    def _derived(self, runs: dict[str, str] | None) -> str:
        return ", ".join(
            (
                f"{self._run_expression(runs)} AS _run",
                # "[R].hSDtDSDRR.[E]" and "hSDtDSDRR" spell the same peptide.
                f"upper(regexp_replace(regexp_replace({self._column('sequence')}, '^\\[.*?\\]\\.', ''),"
                " '\\.\\[.*?\\]$', '')) AS _sequence",
                f"COALESCE({self._column('modifications')}, '') AS _modifications",
                f"CAST({self._column('charge')} AS INTEGER) AS _charge",
                f"CAST({self._column('scan')} AS INTEGER) AS _scan",
                f"COALESCE({self._optional_double('rank')}, 1) AS _rank",
                f"{self._optional_double('qvalue')} AS _qvalue",
                # _pd_raw is read on one thread, so its rowid is the line order of the export.
                "rowid AS _row",
            )
        )

    def _run_expression(self, runs: dict[str, str] | None) -> str:
        if "run_file_name" in self._resolved:
            return f"regexp_replace(regexp_replace({self._column('run_file_name')}, '^.*[\\\\/]', ''), '{RUN_FILE_SUFFIX_PATTERN}', '')"
        if not runs:
            raise ValueError("This PSM export has no Spectrum File column; pass its InputFiles export for the raw runs")
        cases = " ".join(f"WHEN {_literal(file_id)} THEN {_literal(run)}" for file_id, run in runs.items())
        return f"CASE {self._column('file_id')} {cases} END"

    def runs(self) -> set[str]:
        """The runs of the PSM export."""
        return {run for (run,) in self._conn.execute("SELECT DISTINCT _run FROM pd_psms").fetchall()}

    def runs_by_file_id(self) -> dict[str, str]:
        """File ID -> run as the PSM export itself names them, for the file groups of the pg view."""
        rows = self._conn.execute(
            sql_build("SELECT DISTINCT $file_id, _run FROM pd_psms", file_id=self._column("file_id"))
        ).fetchall()
        return dict(rows)

    def row_checks(self) -> list[tuple[list[str], object]]:
        """The groups of _kept_rows for what skips a PSM: a scan that is no number, and missed cleavages, in a tuple."""
        column = self._resolved.get("missed_cleavages")
        return [
            (["_scan"], lambda row: int(row["_scan"])),
            ([column] if column else [], lambda row: (_integer(_float(row.get(column))),)),
        ]

    def spectrum_columns(
        self, batch: pa.RecordBatch, types: dict, missed: tuple[np.ndarray, list], apex: np.ndarray | None = None
    ) -> dict[str, pa.Array]:
        """The run, scan, precursor, retention time (in seconds) and search value columns of the PSMs of *batch*.

        *missed* are the combinations and values of the missed cleavages check; the *apex*
        retention time in minutes, NaN for none, is the rt where given.
        """
        r = self._resolved
        columns = {
            "run_file_name": batch.column("_run").cast(types["run_file_name"]),
            "scan": pa.ListArray.from_arrays(
                pa.array(np.arange(batch.num_rows + 1), pa.int32()),
                batch.column("_scan").cast(types["scan"].value_type),
                type=types["scan"],
            ),
        }
        for field in ("observed_mz", "mass_error_ppm", "posterior_error_probability", "ion_mobility"):
            columns[field] = _masked(*_numbers(batch, r.get(field)), types[field])
        minutes, known = _numbers(batch, r.get("rt"))
        if apex is not None:
            minutes, known = np.where(np.isnan(apex), minutes, apex), known | ~np.isnan(apex)
        columns["rt"] = _masked(minutes * 60, known, types["rt"])
        combinations, values = missed
        columns["missed_cleavages"] = taken([value[0] for value in values], combinations, types["missed_cleavages"])
        return columns

    def score_columns(self, batch: pa.RecordBatch) -> tuple[np.ndarray, np.ndarray, list[str], list[bool]]:
        """Per row and score, whether the PSM has it and its value; the names and directions.

        The scores are the search engine scores, the rank, and the precursor's share of the isolation window.
        """
        keep, values = [], []
        for sources, _, _ in _SCORES:
            value, known = np.zeros(batch.num_rows), np.zeros(batch.num_rows, dtype=bool)
            # The first source with a value gives it.
            for column in reversed(sources):
                found, given = _numbers(batch, column)
                value, known = np.where(given, found, value), known | given
            keep.append(known)
            values.append(value)
        interference, known = _numbers(batch, self._resolved.get("isolation_interference"))
        keep.append(known)
        values.append(1 - interference / 100)
        names = [name for _, name, _ in _SCORES] + ["parent_ion_fraction"]
        higher = [higher_better for _, _, higher_better in _SCORES] + [True]
        return np.column_stack(keep), np.column_stack(values), names, higher


_SCORES = (
    (("Rank",), "rank", False),
    (("XCorr",), "sequest_xcorr", True),
    (("Comet XCorr",), "comet_xcorr", True),
    (("Ions Score",), "mascot_ions_score", True),
    (("Delta Score", "DeltaScore"), "delta_score", True),
    (("SVM Score", "Percolator SVMScore"), "percolator_svm_score", True),
)


def _literal(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


def _float(value: object) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _numbers(batch: pa.RecordBatch, column: str | None) -> tuple[np.ndarray, np.ndarray]:
    """The *column* as _float reads each value, and whether it gives one; none without the column."""
    if column is None or column not in batch.schema.names:
        return np.zeros(batch.num_rows), np.zeros(batch.num_rows, dtype=bool)
    inverse, values = by_distinct(batch, [column], lambda row: _float(row[column]))
    numbers = np.array([0.0 if value is None else value for value in values], dtype=np.float64)
    return numbers[inverse], np.array([value is not None for value in values], dtype=bool)[inverse]


def _masked(values: np.ndarray, known: np.ndarray, kind: pa.DataType) -> pa.Array:
    """*values* as an array of *kind*, null where not *known*; a NaN that is known stays NaN."""
    return pa.array(values, mask=~known).cast(kind)


def score_entries(kind: pa.ListType, keep: np.ndarray, values: np.ndarray, names: list[str], higher: list[bool]) -> pa.Array:
    """The scores of each row that *keep* marks, in score order; null where it has none."""
    return entry_lists(
        kind,
        keep,
        {
            "score_name": np.array(names, dtype=object),
            # Given per kept entry, so that a NaN score stays a value.
            "score_value": pa.array(values[keep], pa.float64()),
            "higher_better": np.array(higher, dtype=bool),
        },
    )


def _integer(value: float | None) -> int | None:
    return None if value is None else int(value)
