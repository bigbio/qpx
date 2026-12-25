"""Bring a QPX dataset from an older specification to the current one, without its source files."""

from __future__ import annotations

import gc
import logging
import os
import re
import shutil
import uuid
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
from typing import Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from qpx.converters.cdap.constants import CANONICAL_LABELS
from qpx.converters.channel_labels import normalize_label
from qpx.converters.ontology_util import dedupe_ontology_entries, describe_views, described_views, refresh_ontology_entries
from qpx.converters.ptm import _add_nterm_dash, _unimod_title_of, name_to_unimod, normalize_peptidoform
from qpx.converters.sdrf import _SAMPLE_TERM_FIELDS, _is_sentinel, _joined_terms, _sample_term
from qpx.converters.utils import canonical_accession
from qpx.core.data import SampleSchema
from qpx.core.data.identity import derive_id
from qpx.core.engine import create_connection
from qpx.core.scan import scan_from_native_id
from qpx.core.semantic_validation import _CANONICAL, _TAGS
from qpx.core.sql import sql_build, validate_identifier
from qpx.core.struct_lists import file_layouts, restore_table, table_records
from qpx.dataset import Dataset
from qpx.transforms.accession_normalizer import ACCESSION_VIEWS, _entry_names, with_accessions
from qpx.transforms.measured_mz import RowFix, follow_measured_mz
from qpx.transforms.producer_rows import (
    Specificity,
    _compensation_voltage_row,
    _diann_feature_row,
    _irt_row,
    _msnet_row,
    _raw_msnet_row,
    _written_by_andes,
    follow_calibrated_rt,
    row_fixes,
)
from qpx.transforms.protein_properties import _rewrite_view
from qpx.transforms.relayout import ID_REFERENCES, ORDINAL_IDS, _quoted
from qpx.transforms.run_names import respell_runs, run_spellings
from qpx.version import QPX_SPEC_VERSION, UNIQUE_DEFINITION_FOOTER_KEY, unique_definition_footer

logger = logging.getLogger(__name__)

_BATCH_ROWS = 50_000
# Derived again from the rewritten rows, and computed links that are not stored any more.
_DROPPED_ID_COLUMNS = ("feature_id", "psm_id", "pg_id", "psm_ids", "pg_ids")
# The columns that hold another view's ids and follow them; the feature's own links are dropped.
# Only the ids of _DROPPED_ID_COLUMNS are derived again: a reference to another view's id
# (prsm.proteoform_id, the proteoform_composition id) keeps its value, as that id does.
_ID_REFERENCES = {
    view: {column: referenced for column, referenced in columns.items() if referenced in ORDINAL_IDS}
    for view, columns in ID_REFERENCES.items()
    if view != "feature"
}
# The feature composite each producer declares (docs/spec/identity.md), by footer `creator`.
_PRODUCER_FEATURE_COMPOSITES = {
    "diann": ("peptidoform", "charge", "run_file_name", "is_decoy", "is_library_decoy"),
    "spectronaut": ("peptidoform", "charge", "run_file_name"),
    "cdap": ("peptidoform", "charge", "run_file_name"),
    "maxquant": ("peptidoform", "charge", "run_file_name", "rt_start", "rt_stop", "scan"),
    "quantms-msstats": ("run_file_name", "peptidoform", "charge", "rt", "scan"),
    "fragpipe": ("quantification_unit_id", "peptidoform", "charge", "compensation_voltage"),
}
# These producers supply PSM ids that cannot be re-derived from the persisted columns.
_PRODUCER_PSM_IDS = {"mzidentml"}
# Labels that converters wrote outside the vocabulary: label-free ones of 1.0.2, and CDAP's column names before 1.4.0.
_LABEL_ERRATA = {"raw": "LFQ", "precursor_area": "LFQ", **CANONICAL_LABELS}
_FILE_LEVEL_DATASET_COLUMNS = ("file_checksums", "file_row_counts", "file_sizes_bytes", "total_structures", "packaged_at")
_NOT_MIGRATED_SUFFIXES = (".h5mu", ".h5ad")
# What the semantic validator removes from a peptidoform to compare it with its sequence.
_MODIFICATION_MARKS = re.compile(rf"{_TAGS}|[-?]")
_LINKED_FEATURES_SQL = "SELECT count(*) FROM read_parquet($source) WHERE len(psm_ids) > 0"
_UNKEPT_PSM_LINKS = (
    "%d features of %s name their PSMs in psm_ids, which a dataset without a psm view cannot keep: "
    "convert the producer's output instead, as qpxc convert andes does an andes directory"
)
# openms-consensus spelled the PSM q-value score `q-value`; score names are snake_case (ontology.md).
_PSM_SCORE_NAMES = {"q-value": "qvalue"}
# The scores that a migration moves to the column they repeat (producer_rows.py), and the producers whose files have them.
_MOVED_SCORES = {
    ("feature", "qvalue"): ("precursor_qvalue", {b"diann", b"spectronaut"}),
    ("pg", "qvalue"): ("pg_qvalue", {b"diann"}),
}
# The pg fields of report columns for which older ontology views name others: the global q-value of Spectronaut was
# qvalue, by the migrate of QPX 1.4.0 pg_qvalue, and the ProteinProphet probability of FragPipe was pg_qvalue.
_PG_FIELDS = {"PG.Qvalue": "global_qvalue", "Protein Probability": "protein_probability"}
# The rows that repeat an id, except the first, or for a feature the first copy holding its group's
# q-value: QPX 1.0.2 repeated a quantms feature once per q-value of its first protein.
_REPEATED_ROWS_SQL = (
    "SELECT position FROM (SELECT v.file_row_number AS position, row_number() OVER "
    "(PARTITION BY v.$id ORDER BY $preferred DESC, v.file_row_number) AS copy "
    "FROM read_parquet($target, file_row_number=true) AS v $join "
    "WHERE v.$id IN (SELECT $id FROM read_parquet($target) GROUP BY $id HAVING count(*) > 1)) "
    "WHERE copy > 1 ORDER BY position"
)
_GROUP_QVALUE_JOIN = (
    "LEFT JOIN (SELECT list_sort(list_distinct(pg_accessions)) AS members, min(global_qvalue) AS qvalue "
    "FROM read_parquet($pg) GROUP BY members) AS g "
    "ON list_sort(list_distinct([member.accession FOR member IN v.pg_accessions])) = g.members"
)


@lru_cache(maxsize=1024)
def _label(value):
    return value if value is None else normalize_label(_LABEL_ERRATA.get(value, value))


def _entries(values):
    return values and [{**entry, "label": _label(entry["label"])} for entry in values]


def _footer(path: Path) -> dict[bytes, bytes]:
    return pq.read_metadata(path).metadata or {}


@contextmanager
def _collections_paused():
    """No cyclic garbage collection within, and collection as it was after.

    A batch is millions of dicts and lists, which reference counting frees; the collections that scanned
    them took a fifth to two fifths of a migration.
    """
    enabled = gc.isenabled()
    gc.disable()
    try:
        yield
    finally:
        if enabled:
            gc.enable()


def _batches(path: Path):
    """The records of *path*, with its struct lists read back as lists."""
    source = pq.ParquetFile(path)
    layouts = file_layouts(source.metadata.metadata)
    try:
        with create_connection() as con:
            for batch in source.iter_batches(_BATCH_ROWS):
                yield table_records(restore_table(con, pa.Table.from_batches([batch]), layouts))
    finally:
        source.close()


def _keep_schema_fields(writer, records: list[dict], named: set[str]) -> list[dict]:
    """Drop columns the current schema no longer has, naming those not in *named* and adding them to it."""
    names = set(writer.arrow_schema.names)
    dropped = set().union(*records) - names
    if dropped - named:
        logger.warning("Dropping columns outside the schema: %s", sorted(dropped - named))
        named |= dropped
    if not dropped:
        return records
    return [{key: value for key, value in record.items() if key in names} for record in records]


@lru_cache(maxsize=65536)
def _accession(value: str) -> str:
    return canonical_accession(value)


def _canonical_accessions(row: dict) -> dict:
    """Bare UniProt accessions, as the converters write them; a null pg_names takes the members' entry names."""
    members = row.get("pg_accessions")
    if "pg_names" in row and row["pg_names"] is None and members and isinstance(members[0], str):
        row = {**row, "pg_names": _entry_names(members)}
    return with_accessions(row, _accession)


def _listed_scores(position: dict) -> dict:
    """The scores of a position as a list: writer 1.2.1.dev5 wrote one struct, with an empty name for none."""
    scores = position.get("scores")
    if isinstance(scores, dict):
        return {**position, "scores": [scores] if scores["score_name"] else None}
    return position


def _modification(entry: dict) -> dict:
    """The Unimod title and accession the converters write, where the old entry named only one of them.

    Writer 1.2.1.dev5 wrote a missing accession as an empty string.
    """
    name, accession = entry["name"], entry["accession"] or None
    positions = entry.get("positions") and [_listed_scores(position) for position in entry["positions"]]
    if accession is None and name:
        number = name_to_unimod(name, (positions or [{}])[0].get("amino_acid"))
        accession = None if number is None else f"UNIMOD:{number}"
    if name and name.startswith("UNIMOD:"):
        name = _unimod_title_of(name)
    return {**entry, "name": name, "accession": accession, "positions": positions}


@lru_cache(maxsize=65536)
def _peptidoform(peptidoform: str) -> str:
    """The canonical peptidoform; MSNet wrote ProForma tags after the mzTab dot of the N-terminus, .[Acetyl]PEPTIDE."""
    if peptidoform.startswith("."):
        peptidoform = _add_nterm_dash(peptidoform.removeprefix("."))
    return normalize_peptidoform(peptidoform)


@lru_cache(maxsize=65536)
def _residues(peptidoform: str) -> str | None:
    """The sequence of a canonical peptidoform; quantms 1.0.2 TMT features spelled modification names into it."""
    return _MODIFICATION_MARKS.sub("", peptidoform) if _CANONICAL.fullmatch(peptidoform) else None


def _repaired_sequence(peptidoform: str, sequence: str | None) -> dict:
    """The sequence read from the peptidoform where they differ, and no missed cleavages counted on the old one."""
    residues = _residues(peptidoform)
    return {"sequence": residues, "missed_cleavages": None} if residues and residues != sequence else {}


def _identity_row(record: dict) -> dict:
    """The rewritten peptidoform, modifications and labels of a psm or feature row, without its old id."""
    row = {key: value for key, value in record.items() if key not in _DROPPED_ID_COLUMNS}
    if record.get("feature_id") is not None and "psm_id" in record:
        row["feature_id"] = record["feature_id"]
    if row.get("peptidoform"):
        row["peptidoform"] = _peptidoform(row["peptidoform"])
        row.update(_repaired_sequence(row["peptidoform"], row.get("sequence")))
    if row.get("modifications"):
        row["modifications"] = [_modification(entry) for entry in row["modifications"]]
    if "consensus_support" in row:
        row = _msnet_row(row)
    for column in ("calculated_mz", "observed_mz"):
        # 0.0 was the old sentinel for an m/z the producer did not report
        if row.get(column) == 0.0:
            row[column] = None
    for column in ("intensities", "additional_intensities"):
        if column in row:
            row[column] = _entries(row[column])
    if row.get("label") is not None:
        row["label"] = _label(row["label"])
    return row


def _psm_row(record: dict) -> dict:
    """A psm row rewritten like a feature row, with its scores under their snake_case names."""
    row = _identity_row(_raw_msnet_row(record) if "reference_file_name" in record else record)
    if row.get("additional_scores"):
        row["additional_scores"] = [
            {**score, "score_name": _PSM_SCORE_NAMES.get(score["score_name"], score["score_name"])}
            for score in row["additional_scores"]
        ]
    return _compensation_voltage_row(row)


def _flat_pg_rows(record: dict) -> list[dict]:
    """One pg row per label of a pre-1.1 row, keyed by a one-run grouped_runs."""
    if not any(record["pg_accessions"]):
        # QPX 1.0 also wrote the precursors for which DIA-NN names no protein, with a blank accession.
        return []
    row = {key: value for key, value in record.items() if key not in _DROPPED_ID_COLUMNS}
    if "run_file_name" in row:
        row["grouped_runs"] = [row.pop("run_file_name")]
    if "intensities" not in row:
        if row.get("label") is not None:
            row["label"] = _label(row["label"])
        return [row]
    entries = row.pop("intensities")
    additional = row.pop("additional_intensities", None) or []
    if not entries:
        return [{**row, "label": None, "intensity": None, "additional_intensities": None}]
    return [
        {
            **row,
            "label": _label(entry["label"]),
            "intensity": entry["intensity"],
            "additional_intensities": [
                {**item, "label": _label(item["label"])} for item in additional if item["label"] == entry["label"]
            ]
            or None,
        }
        for entry in entries
    ]


def _run_row(record: dict) -> dict:
    """A run without the nameless modification that QPX before 1.1.6 read from each blank SDRF cell."""
    named = [entry for entry in record.get("modification_parameters") or [] if entry["accession"] or entry["name"]]
    return {**record, "samples": _entries(record.get("samples")), "modification_parameters": named or None}


def _dataset_row(record: dict) -> dict:
    """File-level columns describe the old files, and this is a new analysis id."""
    row = {key: value for key, value in record.items() if key not in _FILE_LEVEL_DATASET_COLUMNS}
    return {**row, "analysis_id": str(uuid.uuid4())}


def _mz_row(record: dict) -> dict:
    """A spectrum with the run and the scan of its id, ``run:native id``, and without the ion injection time 0.

    QPX 1.0 wrote neither. QPX before 1.1.6 wrote the number after ``scan=`` alone, and before 1.2.0 the time 0 for none.
    """
    run, _, native_id = record["id"].rpartition(":")
    scan = record.get("scan")
    if not isinstance(scan, list):
        scan = scan_from_native_id(native_id) or (None if scan is None else [scan])
    injection_time = record.get("ion_injection_time") or None
    return {"run_file_name": run or None, **record, "scan": scan, "ion_injection_time": injection_time}


# The SDRF converter kept characteristics[cellosaurus accession] as an extra sample column.
_CELLOSAURUS = "cellosaurus_accession"
_SAMPLE_FIELDS = frozenset(SampleSchema.get_arrow_schema().names)
# A key of an SDRF term, such as the AC= of NT=Homo sapiens;AC=NCBITaxon:9606.
_TERM_KEY = re.compile(r"[A-Z]{2}=")
# The separator of the keys of an SDRF cell, a ';' without the space of the old join.
_KEY_SEPARATOR = re.compile(r";(?! )")


def _old_cells(value: str) -> list[str]:
    """The SDRF cells an old conversion joined with ``; `` into *value*, kept as the SDRF gave them.

    When the cells separate their keys with ``;`` alone, every ``; `` is a join, whichever key a cell gives
    first. Otherwise a key such as ``AC=`` belongs to the term before it unless that term has the key already.
    """
    if _KEY_SEPARATOR.search(value):
        return [cell for cell in (cell.strip() for cell in value.split("; ")) if cell]
    cells: list[list[str]] = []
    for part in filter(None, (part.strip() for part in value.split(";"))):
        key = _TERM_KEY.match(part)
        term = cells[-1] if cells and _TERM_KEY.match(cells[-1][0]) else None
        if key and term and not any(given.startswith(key.group()) for given in term):
            term.append(part)
        else:
            cells.append([part])
    return [";".join(cell) for cell in cells]


def _split_terms(row: dict, name: str, *, omit_sentinels: bool) -> None:
    """Write the names of a value holding SDRF terms to *name* and their accessions to its companion, as a conversion does."""
    value = row.get(name)
    if not isinstance(value, str) or not ("NT=" in value or "AC=" in value):
        return
    row[name], accession = _joined_terms((_sample_term(cell, None) for cell in _old_cells(value)), omit_sentinels=omit_sentinels)
    if accession is not None:
        row[f"{name}_accession"] = accession


def _sample_row(record: dict) -> dict:
    """A sample's terms are split into names and accessions, and its old ``cellosaurus_accession`` moves.

    Conversions before specification 1.4 kept a term as the SDRF gave it, such as
    ``NT=Homo sapiens;AC=NCBITaxon:9606``; the characteristics outside the schema are terms too,
    the factor values are not. The old ``cellosaurus_accession`` becomes ``cell_line_accession`` for a
    sample with one cell line: the old converter collected the accessions apart from the ``cell_line``
    names and dropped missing ones, so with several names it cannot tell which accession belongs to which name.
    """
    row = dict(record)
    for name in list(row):
        if name in _SAMPLE_TERM_FIELDS or (name not in _SAMPLE_FIELDS and not name.startswith("factor_")):
            _split_terms(row, name, omit_sentinels=name not in _SAMPLE_TERM_FIELDS)
    accession = row.pop(_CELLOSAURUS, None)
    if _is_sentinel(accession) or not _is_sentinel(row.get("cell_line_accession")):
        return row
    if "; " not in (row.get("cell_line") or "") and "; " not in accession:
        row["cell_line_accession"] = accession
    return row


_ROW_MIGRATIONS = {
    "feature": lambda record: [_identity_row(record)],
    "psm": lambda record: [_psm_row(record)],
    "pg": _flat_pg_rows,
    "run": lambda record: [_run_row(record)],
    "dataset": lambda record: [_dataset_row(record)],
    "mz": lambda record: [_mz_row(record)],
    "sample": lambda record: [_sample_row(record)],
}


def _holds_each_label_once(row: dict) -> bool:
    labels = [entry["label"] for entry in row.get("intensities") or []]
    return len(labels) == len(set(labels))


def _migrated_pairs(view: str, footer: dict[bytes, bytes], records: list[dict], fixes: list[RowFix]) -> list[tuple[dict, dict]]:
    """Keep each source row beside its migrated rows, including producer-specific identities.

    A feature holding a label twice is two features merged into one row, which cannot be told apart: it is left out.
    """
    if view == "feature" and footer.get(b"creator") == b"diann":
        pairs = [(record, _identity_row(_diann_feature_row(record))) for record in records]
    else:
        migrate_row = _ROW_MIGRATIONS.get(view, lambda record: [record])
        pairs = [(record, row) for record in records for row in migrate_row(record)]
    for fix in fixes:
        pairs = [(record, fix(row)) for record, row in pairs]
    if view in ACCESSION_VIEWS:
        pairs = [(record, _canonical_accessions(row)) for record, row in pairs]
    if view == "feature":
        pairs = [(record, _irt_row(row)) for record, row in pairs if _holds_each_label_once(row)]
    return pairs


def _identity_composite(view: str, footer: dict[bytes, bytes]) -> Sequence[str] | None:
    """The columns that the ids of the migrated rows hash, None for those of the schema."""
    if view != "feature":
        return None
    creator = footer.get(b"creator", b"").decode()
    # Files written before the decoy flags joined the DIA-NN composite declare its first three fields.
    if b"identity_composite" in footer and creator != "diann":
        return footer[b"identity_composite"].decode().split(",")
    return _PRODUCER_FEATURE_COMPOSITES.get(creator)


def _extra_column_options(writer_class, source: Path) -> dict:
    """The writer option keeping the source columns outside the schema, such as the SDRF characteristics of a sample."""
    schema = writer_class.view_schema()
    names = pq.read_schema(source).names
    if schema.view_name == "sample":
        # With the accessions split from the values of the characteristics outside the schema.
        names = [name for record in pq.read_table(source).to_pylist() for name in _sample_row(record)]
    kept = [name for name in schema.extension_columns(names) if name != _CELLOSAURUS]
    if not kept:
        return {}
    logger.info("Keeping the %s columns outside the schema as strings: %s", schema.view_name, kept)
    return {"extra_columns": kept}


def _pg_field_rows(record: dict) -> list[dict]:
    """The ontology *record* as a row per report column it names, each under the pg field that now holds the column."""
    if record["view"] != "pg":
        return [record]
    names = (record["source_column_name"] or "").split(";")
    return [
        {**record, "field_name": _PG_FIELDS.get(name, record["field_name"]), "source_column_name": name or None} for name in names
    ]


def _joined_rows(records: list[dict]) -> list[dict]:
    """One row per field and view with the report columns and tools of all, as merge() joins the rows of its datasets."""
    joined: dict[tuple[str, str], dict] = {}
    for record in records:
        row = joined.setdefault((record["view"], record["field_name"]), record)
        for column in ("source_column_name", "source_tool"):
            names = {name for entry in (row, record) for name in (entry[column] or "").split(";")} - {""}
            row[column] = ";".join(sorted(names)) or None
    return list(joined.values())


def _migrate_ontology(source: Path, target: Path) -> int:
    """One row per field and view, naming only fields the migrated views emit, with the current terms."""
    writer_class, suffix = Dataset.writer_for("ontology")
    views = described_views(target.parent, target.name.removesuffix(suffix))
    creators = {view: {path: _footer(path).get(b"creator") for path in files} for view, files in views.items()}
    records = dedupe_ontology_entries(pq.read_table(source).to_pylist())
    follow_measured_mz(records, creators.get("feature", {}))
    records = follow_calibrated_rt(records, creators.get("feature", {}).values())
    records = _joined_rows([row for record in records for row in _pg_field_rows(record)])
    records = refresh_ontology_entries(records, views)
    records = [record for record in records if record["view"] in views]
    entries = _follow_moved_scores(records, creators, describe_views(records, views))
    with writer_class(target) as writer:
        writer.keep_footer(_footer(source), without=(b"software_provider",))
        writer.write_batch(entries)
    return len(entries)


def _follow_moved_scores(records: list[dict], creators: dict[str, dict[Path, bytes | None]], entries: list[dict]) -> list[dict]:
    """Give the row of a column that took the values of a moved score the source of the score's dropped row."""
    kept = {(entry["view"], entry["field_name"]) for entry in entries}
    moved = []
    for record in records:
        view, score = record["view"], record["field_name"]
        column, producers = _MOVED_SCORES.get((view, score), (None, set()))
        if (view, score) not in kept and producers & set(creators[view].values()):
            moved.append({**record, "field_name": column})
    return _joined_rows([*entries, *moved])


def _followed(value, new_ids: dict[int, int], field: str):
    """*value* with the new ids: one id, a list of them, or a list of structs whose *field* holds one."""
    if field:
        # The field cannot be null, so an id the map lacks stays.
        return [{**item, field: new_ids.get(item[field], item[field])} for item in value]
    if isinstance(value, list):
        return [new_ids.get(item) for item in value]
    return new_ids.get(value)


def _keep_psm_ids(pairs: list[tuple[dict, dict]], first: int) -> None:
    """Give the migrated mzIdentML rows, of which *pairs* holds those from position *first* on, the ids they had.

    QPX 1.0 wrote none. Its rows get the hash of their position, because rows of one peptide linked to several
    partners are alike in the composite.
    """
    for position, (record, row) in enumerate(pairs, first):
        row["psm_id"] = record["psm_id"] if "psm_id" in record else derive_id([row["run_file_name"], position])


def _follow_ids(pairs: list[tuple[dict, dict]], references: dict[str, dict[int, int]]) -> None:
    """Give each migrated row the new ids its references hold."""
    for _, row in pairs:
        for reference, new_ids in references.items():
            column, _, field = reference.partition(".")
            if row.get(column) is not None:
                row[column] = _followed(row[column], new_ids, field)


def _warn_unkept_psm_links(files: dict[str, list[Path]]) -> None:
    """Say which features lose the PSMs their psm_ids name: without a psm view, no psm.feature_id can keep them."""
    for path in [] if files["psm"] else files["feature"]:
        if "psm_ids" in pq.read_schema(path).names:
            with create_connection() as con:
                ((linked,),) = con.sql(sql_build(_LINKED_FEATURES_SQL, source=_quoted(path))).fetchall()
            if linked:
                logger.warning(_UNKEPT_PSM_LINKS, linked, path.name)


def _migrate_view(
    view: str, source: Path, target: Path, ids: dict[str, dict[int, int]], *, track: bool, specificity: Specificity | None = None
) -> int:
    """Migrate the rows of *source* to *target*, following the views already in *ids*.

    With *track*, the view's old ids are added to *ids* with their new ones, matched
    by row position: the writer keeps the order of its rows.
    Only an andes bundle conversion supplies *specificity*, since it reads the source PSMs.
    """
    if view == "ontology":
        return _migrate_ontology(source, target)
    writer_class, _ = Dataset.writer_for(view)
    footer = _footer(source)
    fixes = row_fixes(source, view, footer, specificity)
    keep_ids = view == "psm" and footer.get(b"creator", b"").decode() in _PRODUCER_PSM_IDS
    references = {column: ids.get(referenced, {}) for column, referenced in _ID_REFERENCES.get(view, {}).items()}
    spellings = run_spellings(view, source)
    old_ids = []
    rows = source_rows = 0
    dropped: set[str] = set()
    composite = _identity_composite(view, footer)
    with writer_class(target, identity_composite=composite, **_extra_column_options(writer_class, source)) as writer:
        # The rows are now those that qpx writes for the creator, and the andes fix sets unique itself.
        without = (b"software_provider", UNIQUE_DEFINITION_FOOTER_KEY) if _written_by_andes(footer) else (b"software_provider",)
        writer.keep_footer(footer | unique_definition_footer(writer.arrow_schema.names, footer), without)
        with _collections_paused():
            for records in _batches(source):
                pairs = _migrated_pairs(view, footer, records, fixes)
                respell_runs(pairs, spellings)
                _follow_ids(pairs, references)
                if keep_ids:
                    _keep_psm_ids(pairs, source_rows)
                if track:
                    old_ids.extend(record.get(ORDINAL_IDS[view]) for record, _ in pairs)
                writer.write_batch(_keep_schema_fields(writer, [row for _, row in pairs], dropped))
                rows += len(pairs)
                source_rows += len(records)
    if view == "feature" and source_rows > rows:
        logger.warning("Dropped %d features of %s that hold a label twice", source_rows - rows, source.name)
    if track:
        _track_ids(view, target, old_ids, ids)
    return rows


def _track_ids(view: str, target: Path, old_ids: list, ids: dict[str, dict[int, int]]) -> None:
    """Add the new id of each of *old_ids* to *ids*, read back from the rows of *target* in the same order."""
    # A writer given no rows writes no file.
    if not old_ids:
        return
    new_ids = pq.read_table(target, columns=[ORDINAL_IDS[view]]).column(0).to_pylist()
    ids.setdefault(view, {}).update((old, new) for old, new in zip(old_ids, new_ids) if old is not None)


def _repeated_rows(target: Path, id_field: str) -> list[int]:
    """The positions of the rows of *target* that repeat an id, without the copy that stays."""
    feature_suffix, pg_suffix = Dataset.writer_for("feature")[1], Dataset.writer_for("pg")[1]
    pg = target.with_name(target.name.removesuffix(feature_suffix) + pg_suffix)
    grouped = target.name.endswith(feature_suffix) and pg.is_file()
    sql = sql_build(
        _REPEATED_ROWS_SQL,
        id=validate_identifier(id_field),
        target=_quoted(target),
        preferred="g.members IS NOT NULL AND v.pg_global_qvalue IS NOT DISTINCT FROM g.qvalue" if grouped else "true",
        join=sql_build(_GROUP_QVALUE_JOIN, pg=_quoted(pg)) if grouped else "",
    )
    with create_connection() as con:
        return [position for (position,) in con.sql(sql).fetchall()]


def _drop_repeated_ids(target: Path) -> int:
    """Keep one row per id of *target*, returning the rows dropped."""
    id_field = _footer(target)[b"primary_key"].decode()
    positions = _repeated_rows(target, id_field)
    if not positions:
        return 0
    logger.warning("Dropping %d rows of %s that repeat a %s", len(positions), target.name, id_field)
    dropped = np.asarray(positions, dtype=np.int64)
    offset = 0

    def without_repeats(table: pa.Table) -> pa.Table:
        nonlocal offset
        index = np.arange(offset, offset + table.num_rows, dtype=np.int64)
        offset += table.num_rows
        return table.filter(pa.array(np.isin(index, dropped, invert=True)))

    staging = target.with_name(f".{target.name}.deduplicated")
    try:
        _rewrite_view(target, staging, without_repeats)
        os.replace(staging, target)
    finally:
        staging.unlink(missing_ok=True)
    return len(positions)


def _without_repeated_ids(output: Path, files: dict[str, list[Path]], written: dict[str, int]) -> dict[str, int]:
    """The rows left per view once the repeated feature and psm ids are dropped.

    Runs after every view: a feature copy is chosen by its pg group, and a dropped
    copy shares its id with the kept one, which the references follow.
    """
    dropped = {
        view: sum(_drop_repeated_ids(output / path.name) for path in files[view] if (output / path.name).is_file())
        for view in ("feature", "psm")
        if view in written
    }
    return {view: rows - dropped.get(view, 0) for view, rows in written.items()}


def _append_migration_step(target: Path, source_version: str) -> None:
    """Record the migration as the last provenance step."""
    from qpx._version import __version__
    from qpx.writers.provenance import append_provenance_step

    step = {
        "step_category": "format_conversion",
        "step_name": "qpxc migrate",
        "tool_name": "qpx",
        "tool_version": __version__,
        "parameters": [{"key": "source_qpx_version", "value": source_version}],
    }
    append_provenance_step(target, target, step)


def migrate_dataset(source: Path, output: Path) -> dict[str, int]:
    """Write *source* under the current specification to the new folder *output*.

    Returns the rows written per view. Views keep their file names. Ids are derived
    again, except for mzIdentML psm_id values that cannot be reproduced from the
    stored columns. The columns that hold ids, such as `psm.feature_id` and
    `site.pg_id`, follow them, and labels, peptidoforms, sequences, modification
    names and UniProt accessions take their canonical spelling. DIA-NN feature ids use the
    current composite and library-decoy flags, with the old caret prefix removed
    from their peptidoforms. Where QPX before 1.4.0 wrote the theoretical m/z as
    `observed_mz`, it becomes the measured one, or null if the file has none.
    Rows that repeat an id keep one copy, and a feature holding a label twice is
    dropped. Sample and run keep their columns outside the schema.
    MSNet psm files take the columns scripts/convert_msnet.py writes, also those it
    never converted, and a null is_decoy there becomes False.
    psm run names an old converter spelled apart from run.parquet take its spelling
    when each matches one run, and a run that only run.parquet names apart takes the name of its data file.
    A fixed modification the old file left out cannot be recovered: re-convert
    from the source files to get one.
    """
    source, output = Path(source), Path(output)
    output.mkdir(parents=True, exist_ok=False)
    names = Dataset.structure_names()
    first, last = ("feature", "psm"), ("ontology",)
    order = [*first, *[name for name in names if name not in (*first, *last)], *last]
    files = {view: sorted(source.glob(f"*{Dataset.writer_for(view)[1]}")) for view in order}
    # Only the ids some view of this dataset refers to are kept, old to new.
    tracked = {referenced for view in order if files[view] for referenced in _ID_REFERENCES.get(view, {}).values()}
    _warn_unkept_psm_links(files)
    written: dict[str, int] = {}
    ids: dict[str, dict[int, int]] = {}
    migrated_files = set()
    source_version = "unknown"
    for view in order:
        for path in files[view]:
            source_version = _footer(path).get(b"qpx_version", source_version.encode()).decode()
            target = output / path.name
            written[view] = written.get(view, 0) + _migrate_view(view, path, target, ids, track=view in tracked)
            migrated_files.add(path)
    written = _without_repeated_ids(output, files, written)
    for path in sorted(source.iterdir()):
        if path in migrated_files or not path.is_file():
            continue
        if path.suffix in _NOT_MIGRATED_SUFFIXES:
            logger.warning("%s is not migrated: build it again from the migrated views", path.name)
        else:
            shutil.copy2(path, output / path.name)
    for path in sorted(output.glob(f"*{Dataset.writer_for('provenance')[1]}")):
        _append_migration_step(path, source_version)
    logger.info("Migrated %s from QPX %s to %s", source, source_version, QPX_SPEC_VERSION)
    return written
