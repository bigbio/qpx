"""MaxQuant SILAC multiplets: channel labels, ratios and the partners identified by MS/MS."""

from __future__ import annotations

import re
from pathlib import Path

import duckdb

from qpx.converters.channel_labels import silac_labels
from qpx.converters.maxquant.constants import MQ_LABEL_LETTERS
from qpx.core.sql import literal_path, sql_build

# MaxQuant's whole-multiplet ratio columns: "Ratio H/L".
_RATIO_COLUMN = re.compile(r"Ratio ([LMH])/([LMH])")


def ratio_letters(columns) -> set[str]:
    """Multiplet letters of the ratio columns (``Ratio H/L``) MaxQuant writes for SILAC; empty otherwise."""
    return {letter for column in columns if (match := _RATIO_COLUMN.fullmatch(column)) for letter in match.groups()}


def multiplet_labels(letters, run_labels: dict[str, set[str]], experiment_type: str) -> dict[str, str]:
    """MaxQuant multiplet letter (``L``, ``M``, ``H``) -> canonical SILAC label, lightest first.

    The letters take the SDRF's SILAC labels in plex order, or ``SILAC
    light``/``medium``/``heavy`` without an SDRF. Empty for output without
    multiplets; an SDRF that disagrees with the output raises.
    """
    letters = sorted(set(letters), key=MQ_LABEL_LETTERS.index)
    if not letters:
        if experiment_type == "SILAC":
            raise ValueError("The SDRF declares SILAC labels, but the MaxQuant output has no SILAC multiplets")
        return {}
    if not run_labels:
        return dict(zip(letters, ["SILAC light", "SILAC heavy"] if len(letters) == 2 else silac_labels()))
    declared = set().union(*run_labels.values())
    labels = [label for label in silac_labels() if label in declared]
    if experiment_type != "SILAC" or len(labels) != len(letters):
        raise ValueError(
            f"The MaxQuant output has SILAC multiplets {'/'.join(letters)}, "
            f"but the SDRF declares {experiment_type} labels {sorted(declared)}"
        )
    return dict(zip(letters, labels))


def ratio_columns(multiplet: dict[str, str], letter: str, experiment: str = "") -> list[tuple[str, str]]:
    """The ratio columns of *letter* over each lighter label, with their names ``ratio_<num>_<den>`` and ``ratio_<num>_<den>_normalized``.

    MaxQuant divides the heavier label by the lighter (``Ratio H/L``, ``Ratio H/M``).
    *experiment* names the proteinGroups.txt columns of one experiment (``Ratio H/L Mix1``).
    """
    letters = list(multiplet)
    return [
        (
            " ".join(filter(None, (f"Ratio {letter}/{denominator}{column_suffix}", experiment))),
            f"ratio_{letter.lower()}_{denominator.lower()}{name_suffix}",
        )
        for denominator in letters[: letters.index(letter)]
        for column_suffix, name_suffix in (("", ""), (" normalized", "_normalized"))
    ]


def identified_states(conn: duckdb.DuckDBPyConnection, columns: set[str], evidence_path: str) -> dict[int, list[int]]:
    """evidence ``id`` -> the SILAC labeling states identified by MS/MS, from the loaded ``evidence`` table.

    evidence.txt leaves ``Labeling State`` empty on a multiplet with several
    sequenced partners (``MULTI-MSMS``), whose states are in the msms.txt
    MaxQuant writes beside it.
    """
    if "id" not in columns:
        return {}
    sources = ['SELECT TRY_CAST("id" AS BIGINT) AS id, TRY_CAST("Labeling State" AS INTEGER) AS state FROM evidence']
    params = []
    msms_path = Path(evidence_path).with_name("msms.txt")
    if msms_path.exists():
        sources.append(
            'SELECT TRY_CAST("Evidence ID" AS BIGINT), TRY_CAST("Labeling state" AS INTEGER)'
            " FROM read_csv_auto($1, delim='\t', header=true, auto_detect=true, null_padding=true)"
        )
        params.append(literal_path(msms_path))
    rows = conn.execute(
        sql_build(
            "SELECT id, LIST(DISTINCT state) FROM ($sources) WHERE state >= 0 GROUP BY id",
            sources=" UNION ALL ".join(sources),
        ),
        params,
    ).fetchall()
    return dict(rows)
