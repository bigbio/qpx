"""The measured m/z that ``qpxc migrate`` gives the rows for which an older QPX wrote another one."""

from __future__ import annotations

import json
import math
import re
from collections.abc import Callable
from functools import lru_cache, partial
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from qpx.converters.channel_labels import _PLEX_UNIMOD
from qpx.converters.ontology_util import described_views
from qpx.converters.ptm import UNIMOD_MASS
from qpx.core.data.schema import SOURCE_DATASET_COLUMN
from qpx.core.engine import create_connection
from qpx.core.sql import sql_build, validate_identifier
from qpx.dataset import Dataset
from qpx.transforms.mantissa import MANTISSA_BITS, rounding_plan
from qpx.transforms.relayout import _quoted
from qpx.version import parse_spec_version
from qpx.writers.base import MANTISSA_BITS_FOOTER_KEY

# One m/z as two float32 values, from two columns of a report, differs by less than this.
_SAME_MZ_PPM = 0.15
# No measured precursor m/z is this far from the calculated one.
_MEASURED_MZ_PPM = 100
# The intensity name under which Spectronaut files kept the measured m/z before it was observed_mz.
_CALIBRATED_MZ = "precmz_calibrated"
# The report column of the measured m/z of Spectronaut, and those of the theoretical one, by footer ``creator``.
_CALIBRATED_MZ_COLUMN = "FG.PrecMzCalibrated"
_THEORETICAL_MZ_COLUMNS = {b"diann": "Precursor.Mz", b"fragpipe": "M/Z", b"spectronaut": "FG.PrecMz"}
_UNMEASURED_MZ_SQL = """
SELECT $dataset AS dataset FROM read_parquet($source) WHERE $single GROUP BY dataset
HAVING avg((abs(1e6 * (observed_mz::DOUBLE / calculated_mz - 1)) BETWEEN $nearest AND $farthest)::INT) < 0.5
"""
_UNIMOD_TAG = re.compile(r"\[UNIMOD:(\d+)\]")
RowFix = Callable[[dict], dict]
IsRounded = Callable[[float, dict], bool]


def _exact_runs(source: Path, view: str) -> set[str]:
    """The runs of *source* with a value of more mantissa bits than a relayout, which rounds every row, leaves."""
    exact_runs = set()
    with pq.ParquetFile(source) as file:
        schema = file.schema_arrow
        kept_bits = {
            name: bits
            for name, bits in rounding_plan(MANTISSA_BITS[view], schema).items()
            if name in schema.names and pa.types.is_float32(schema.field(name).type)
        }
        for batch in file.iter_batches(columns=["run_file_name", *kept_bits]):
            exact = np.zeros(batch.num_rows, dtype=bool)
            for name, bits in kept_bits.items():
                exact |= batch[name].to_numpy(zero_copy_only=False).view(np.uint32) & ((1 << (23 - bits)) - 1) != 0
            exact_runs.update(batch["run_file_name"].filter(pa.array(exact)).unique().to_pylist())
    return exact_runs


def _rounding(source: Path, view: str, footer: dict[bytes, bytes], column: str) -> IsRounded:
    """Whether a relayout rounded a value of the *column* of a row of *source*.

    The footer states the rounded columns, until save_structure() or a merge of files that differ in them drops that.
    """
    if MANTISSA_BITS_FOOTER_KEY in footer:
        stated = column in json.loads(footer[MANTISSA_BITS_FOOTER_KEY])
        return lambda value, row: stated
    # QPX 1.4.0 was the first to round values, and a rewrite states the specification of the QPX that made it.
    if (parse_spec_version(footer.get(b"qpx_version", b"").decode()) or (1, 0)) < (1, 4):
        return lambda value, row: False
    # A tool can write a value of so few bits itself, but not all those of a run.
    exact, scale = _exact_runs(source, view), 2 ** (MANTISSA_BITS[view][column] + 1)
    return lambda value, row: (math.frexp(value)[0] * scale).is_integer() and row["run_file_name"] not in exact


@lru_cache(maxsize=65536)
def _label_mass(peptidoform: str) -> float:
    """The mass of the isobaric labels of *peptidoform*."""
    accessions = map(int, _UNIMOD_TAG.findall(peptidoform))
    return sum(UNIMOD_MASS[accession] for accession in accessions if accession in _PLEX_UNIMOD.values())


def _maxquant_row(row: dict, is_rounded: IsRounded) -> dict:
    """A MaxQuant row with the measured m/z where observed_mz is another.

    QPX before 1.4.0 wrote the theoretical m/z that MaxQuant reports beside MaxQuant's mass error, so there the two m/z
    values are one and the error is another. Without an error nothing was measured. An error with the mass of
    isobaric labels is so large that it no longer gives the m/z once it is rounded. The psm view of QPX 1.4.0
    added such an error to the m/z that has the labels already.
    """
    observed, calculated, error = row.get("observed_mz"), row.get("calculated_mz"), row.get("mass_error_ppm")
    if not observed or not calculated:
        return row
    difference = 1e6 * (observed / calculated - 1)
    if abs(difference) > _SAME_MZ_PPM:
        measured = observed - _label_mass(row["peptidoform"]) / row["charge"]
        if abs(measured - calculated) < abs(observed - calculated):
            return {**row, "observed_mz": measured, "mass_error_ppm": 1e6 * (measured / calculated - 1)}
        return row
    if error is None or (abs(error) * 2**-13 > _SAME_MZ_PPM and is_rounded(error, row)):
        return {**row, "observed_mz": None, "mass_error_ppm": None}
    return {**row, "observed_mz": calculated * (1 + error * 1e-6)} if abs(error - difference) > _SAME_MZ_PPM else row


def _without_intensity(entries: list[dict], name: str) -> list[dict]:
    """The additional_intensities *entries* without the intensity *name*, and without those that held no other."""
    kept = [
        {**entry, "intensities": [item for item in entry["intensities"] if item["intensity_name"] != name]} for entry in entries
    ]
    return [entry for entry in kept if entry["intensities"]]


def _spectronaut_row(row: dict, mz_columns: set[str], is_rounded: IsRounded) -> dict:
    """A Spectronaut row with the measured m/z, which QPX before 1.4.0 wrote as the intensity precmz_calibrated.

    It wrote the theoretical FG.PrecMz as observed_mz, also of a precursor without the measured one. The *mz_columns*
    that the ontology view names tell this. Those of a merge with a newer dataset name both columns: the older
    rows are then those with the score qvalue, which conversions no longer write since 1.4.0.
    """
    entries = row.get("additional_intensities") or []
    values = (
        item["intensity_value"] for entry in entries for item in entry["intensities"] if item["intensity_name"] == _CALIBRATED_MZ
    )
    measured = next(values, None)
    if measured is not None:
        return {
            **row,
            "observed_mz": None if is_rounded(measured, row) else measured,
            "additional_intensities": _without_intensity(entries, _CALIBRATED_MZ) or None,
        }
    older = _CALIBRATED_MZ_COLUMN not in mz_columns or any(
        score["score_name"] == "qvalue" for score in row.get("additional_scores") or []
    )
    return {**row, "observed_mz": None} if older and _THEORETICAL_MZ_COLUMNS[b"spectronaut"] in mz_columns else row


def _diann_row(row: dict, unmeasured: set[str | None]) -> dict:
    """A DIA-NN feature without an observed_mz that was not measured, nor its distance from the calculated one as the mass error.

    The *unmeasured* source datasets are those whose rows hold such an m/z, None for a file that is no merge. QPX 1.4.0
    also took the mass of a label for the error of a plexDIA multiplet that was not measured in its lightest channel.
    """
    if row.get(SOURCE_DATASET_COLUMN) in unmeasured:
        return {**row, "observed_mz": None, "mass_error_ppm": None}
    if row.get("channel_details") and abs(row.get("mass_error_ppm") or 0) > _MEASURED_MZ_PPM:
        return {**row, "mass_error_ppm": None}
    return row


def _fragpipe_row(row: dict) -> dict:
    """A FragPipe feature without the theoretical m/z that QPX before 1.4.0 wrote as observed_mz of one without a PSM."""
    theoretical = row.get("mass_error_ppm") is None and row.get("observed_mz") == row.get("calculated_mz")
    return {**row, "observed_mz": None} if theoretical else row


def _openms_row(row: dict) -> dict:
    """An openms-consensus feature without the m/z of a sub-feature that OpenMS placed at the theoretical one.

    A conversion compares the two in double precision, as the mass error did in files of QPX before 1.4.0. It does
    not for the multiplets of MS1 labels, which have channel_details: their m/z is that of a measured partner.
    QPX before 1.1.3 wrote no error. There the two are compared as float32, and for label-free features only: OpenMS
    measures the m/z of each isobaric one, and 1 % of them are equal by chance.
    """
    error = row.get("mass_error_ppm")
    if error is None:
        label_free = [entry["label"] for entry in row.get("intensities") or []] == ["LFQ"]
        theoretical = label_free and row.get("observed_mz") == row.get("calculated_mz")
    else:
        theoretical = abs(error) < 1e-6 and not row.get("channel_details")
    return {**row, "observed_mz": None, "mass_error_ppm": None} if theoretical else row


def _sources(records: list[dict], view: str, field: str) -> list[tuple[dict, set[str]]]:
    """The ontology rows of the *field* of *view*, each with the report columns it names: a merge joins those of its sources."""
    return [
        (record, set((record["source_column_name"] or "").split(";")))
        for record in records
        if (record["view"], record["field_name"]) == (view, field)
    ]


def source_columns(source: Path, view: str, field: str) -> set[str] | None:
    """The report columns that the ontology file describing the *view* file *source* names for *field*, or None without that row."""
    suffix = Dataset.writer_for("ontology")[1]
    for path in source.parent.glob(f"*{suffix}"):
        if source in described_views(source.parent, path.name.removesuffix(suffix)).get(view, []):
            columns = [names for _, names in _sources(pq.read_table(path).to_pylist(), view, field)]
            return set().union(*columns) if columns else None
    return None


def _unmeasured_datasets(source: Path) -> set[str | None]:
    """The source datasets of a DIA-NN file whose observed_mz was not measured, None for a file that is no merge.

    It is the theoretical Precursor.Mz, which the ontology file names, except that of a merge, which names the columns
    of every source. Or it is the centre of an isolation window, which QPX 1.1.0 to 1.1.5 took from the MS info for a
    report without that column. In most rows, neither is at a distance from the calculated_mz that a measured one has.
    plexDIA multiplets are left out: QPX before 1.4.0 wrote none, and a heavier partner is the mass of its label away.
    """
    columns = pq.read_schema(source).names
    merged = SOURCE_DATASET_COLUMN in columns
    mz_columns = None if merged else source_columns(source, "feature", "observed_mz")
    if mz_columns is not None and _THEORETICAL_MZ_COLUMNS[b"diann"] in mz_columns:
        return {None}
    query = sql_build(
        _UNMEASURED_MZ_SQL,
        dataset=validate_identifier(SOURCE_DATASET_COLUMN) if merged else "NULL",
        source=_quoted(source),
        single="channel_details IS NULL" if "channel_details" in columns else "true",
        nearest=str(_SAME_MZ_PPM if mz_columns is None else 0),
        farthest=str(_MEASURED_MZ_PPM),
    )
    with create_connection() as con:
        return {name for (name,) in con.sql(query).fetchall()}


def measured_mz_fix(source: Path, view: str, footer: dict[bytes, bytes]) -> RowFix | None:
    """The fix that gives the *view* rows of *source* their measured m/z, or None."""
    creator = footer.get(b"creator")
    if creator == b"maxquant" and view in ("feature", "psm"):
        return partial(_maxquant_row, is_rounded=_rounding(source, view, footer, "mass_error_ppm"))
    if view != "feature":
        return None
    if creator == b"diann":
        return partial(_diann_row, unmeasured=_unmeasured_datasets(source))
    if creator == b"spectronaut":
        is_rounded = _rounding(source, view, footer, "additional_intensities")
        mz_columns = source_columns(source, "feature", "observed_mz") or set()
        return partial(_spectronaut_row, mz_columns=mz_columns, is_rounded=is_rounded)
    return {b"fragpipe": _fragpipe_row, b"openms-consensus": _openms_row}.get(creator)


def follow_measured_mz(records: list[dict], features: dict[Path, bytes | None]) -> None:
    """Name the source of the m/z that the migrated *features*, given with their creators, hold in the ontology *records*."""
    theoretical = {column for creator, column in _THEORETICAL_MZ_COLUMNS.items() if creator in features.values()}
    for record, names in _sources(records, "feature", "observed_mz"):
        if replaced := names & theoretical:
            spectronaut = [path for path, creator in features.items() if creator == b"spectronaut"]
            if any(len(pq.read_table(path, columns=["observed_mz"]).column(0).drop_null()) for path in spectronaut):
                names = names | {_CALIBRATED_MZ_COLUMN}
            record["source_column_name"] = ";".join(sorted(names - replaced)) or None
