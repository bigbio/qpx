"""Protein-group memberships and the Arrow columns of the DIA-NN pg records of a report batch."""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.utils import is_contaminant_accession
from qpx.core.lazy_pandas import pd

# DIA-NN decoy protein-accession prefixes (mirrors feature_adapter is_decoy logic).
_DECOY_PREFIXES = ("DECOY_", "decoy_", "rev_", "REV_")

# Protein-group scores DIA-NN repeats on every precursor row of a group and
# channel, with whether higher is better. A plexDIA report gives each channel its
# own. Older reports may omit any of them.
_CHANNEL_SCORES = {
    "global_qvalue": False,
    "pg_qvalue": False,
    "gg_qvalue": False,
    "pg_pep": False,
    "lib_pg_qvalue": False,
    "protein_qvalue": False,
    "pg_maxlfq_quality": True,
    "genes_maxlfq_quality": True,
    "genes_maxlfq_unique_quality": True,
    "pg_maxlfq_empirical_quality": True,
    "genes_maxlfq_empirical_quality": True,
    "genes_maxlfq_empirical_unique_quality": True,
}

# Protein-group scores carried in additional_scores (pg.md); pg_qvalue is the flat column only.
_ADDITIONAL_SCORES = (
    "pg_pep",
    "lib_pg_qvalue",
    "protein_qvalue",
    "pg_maxlfq_quality",
    "genes_maxlfq_quality",
    "genes_maxlfq_unique_quality",
    "pg_maxlfq_empirical_quality",
    "genes_maxlfq_empirical_quality",
    "genes_maxlfq_empirical_unique_quality",
)

# Additional protein-group quantities and their intensity names (pg.md). PG.MaxLFQ
# ("lfq") is the primary intensity instead when the report has no PG.Quantity.
_ADDITIONAL_QUANTITIES = (
    ("lfq", "maxlfq"),
    ("pg_normalised", "normalize_intensity"),
    ("pg_topn", "topn"),
    ("genes_maxlfq", "genes_maxlfq"),
    ("genes_maxlfq_unique", "genes_maxlfq_unique"),
    ("genes_topn", "genes_topn"),
    # DIA-NN 1.8 reports.
    ("genes_quantity", "genes_quantity"),
    ("genes_normalised", "genes_normalize_intensity"),
)


def _pg_members(value) -> list[str]:
    """Return the deduplicated, sorted protein-group membership."""
    if pd.isna(value):
        return []
    return sorted({part.strip() for part in str(value).split(";") if part.strip()})


def _canonical_pg_membership(value) -> str:
    """Return one order-independent key for a DIA-NN protein group."""
    return ";".join(_pg_members(value))


def _membership_fields(key: str) -> tuple[list[str], bool, bool]:
    """Return the members, decoy flag and contaminant flag of a canonical membership key.

    A PG made up ENTIRELY of decoy proteins is a decoy group. DIA-NN reports a
    decoy precursor under its target's protein group and flags it only in the
    ``Decoy`` column, so ``DiannPgAdapter`` selects those accessions with a
    ``DECOY_`` prefix; the prefix also covers decoy entries of a target-decoy FASTA.
    """
    members = _pg_members(key)
    is_decoy = all(acc.startswith(_DECOY_PREFIXES) for acc in members)
    return members, is_decoy, any(is_contaminant_accession(acc) for acc in members)


def _sorted_codes(values: pa.ChunkedArray) -> tuple[np.ndarray, list]:
    """Rank each value among the distinct non-null values in Python sort order, -1 for null.

    Returns the ranks and the sorted distinct values, so grouping and ordering on
    the ranks follow the values as pandas sorts them.
    """
    encoded = pc.dictionary_encode(values.combine_chunks())
    distinct = encoded.dictionary.to_pylist()
    order = sorted(range(len(distinct)), key=distinct.__getitem__)
    rank = np.empty(len(distinct) + 1, dtype=np.int64)
    rank[order] = np.arange(len(distinct))
    rank[-1] = -1
    return rank[pc.fill_null(encoded.indices, -1).to_numpy()], [distinct[index] for index in order]


def _text(column: pa.ChunkedArray) -> pa.ChunkedArray:
    """A name or gene column as text: DuckDB types a TSV report's all-numeric gene column as numbers."""
    if pa.types.is_string(column.type) or pa.types.is_large_string(column.type):
        return column
    return pc.cast(column, pa.string())


def _repeat(value: str, rows: int) -> pa.Array:
    """*value* in each of *rows* rows."""
    return pa.array([value]).take(np.zeros(rows, dtype=np.int64))


def _lists(list_type: pa.DataType, lengths: np.ndarray, values: pa.Array, null: np.ndarray | None = None) -> pa.ListArray:
    """A *list_type* array whose rows hold *lengths* consecutive *values*, null where *null*."""
    offsets = pa.array(np.concatenate([[0], np.cumsum(lengths)]), pa.int32())
    return pa.ListArray.from_arrays(offsets, values, type=list_type, mask=None if null is None else pa.array(null))


def _structs(struct_type: pa.DataType, *children: pa.Array) -> pa.StructArray:
    """A *struct_type* array of *children*, in field order."""
    return pa.StructArray.from_arrays(list(children), fields=list(struct_type))


def _intensity_columns(schema: pa.Schema, labels: pa.Array, values: dict[str, np.ndarray]) -> dict[str, pa.Array]:
    """Build each channel's ``intensities`` entry and ``additional_intensities``.

    Raw PG.Quantity is preferred for the primary value. Reports that omit it use
    MaxLFQ as a compatibility fallback; the experimental channel remains the
    label, while "maxlfq" is recorded as the algorithm name in
    additional_intensities. A channel with no quantity keeps its label with a
    null intensity, since the group was identified in the run. *values* holds
    each quantity of each channel, NaN where it has none.
    """
    has_raw = ~np.isnan(values["pg_quantity_raw"])
    primary = np.where(has_raw, values["pg_quantity_raw"], values["lfq"])
    quantified = ~np.isnan(primary)
    entry = schema.field("intensities").type.value_type
    cv_type = entry.field("cv_params").type
    methods = pa.array(["PG.MaxLFQ", "PG.Quantity"]).take(has_raw[quantified].astype(np.int64))
    cv_params = _lists(
        cv_type, quantified, _structs(cv_type.value_type, _repeat("quantification_method", len(methods)), methods), ~quantified
    )
    intensity = pa.array(primary, pa.float32(), from_pandas=True)
    intensities = _lists(
        schema.field("intensities").type, np.ones(len(primary), dtype=np.int64), _structs(entry, labels, intensity, cv_params)
    )

    quantities = np.column_stack([values[alias] for alias, _ in _ADDITIONAL_QUANTITIES])
    listed = ~np.isnan(quantities)
    listed[:, 0] &= has_raw  # MaxLFQ is the primary intensity of a channel without PG.Quantity
    counts = listed.sum(axis=1)
    additional_type = schema.field("additional_intensities").type
    element = additional_type.value_type
    entries_type = element.field("intensities").type
    entries = _structs(
        entries_type.value_type,
        pa.array([name for _, name in _ADDITIONAL_QUANTITIES]).take(np.nonzero(listed)[1]),
        pa.array(quantities[listed], pa.float32()),
    )
    with_entries = counts > 0
    additional = _lists(
        additional_type,
        with_entries,
        _structs(element, labels.filter(pa.array(with_entries)), _lists(entries_type, counts[with_entries], entries)),
        ~with_entries,
    )
    return {"intensities": intensities, "additional_intensities": additional}


def _additional_scores(schema: pa.Schema, scores: np.ndarray) -> pa.ListArray:
    """Each channel's PG scores without a dedicated pg column, null when it has none.

    *scores* holds the ``_ADDITIONAL_SCORES`` of each channel, NaN where it has none.
    """
    present = ~np.isnan(scores)
    counts = present.sum(axis=1)
    columns = np.nonzero(present)[1]
    score_type = schema.field("additional_scores").type
    entries = _structs(
        score_type.value_type,
        pa.array(_ADDITIONAL_SCORES).take(columns),
        pa.array(scores[present]),
        pa.array([_CHANNEL_SCORES[name] for name in _ADDITIONAL_SCORES]).take(columns),
    )
    return _lists(score_type, counts, entries, counts == 0)


class _BatchCodes(NamedTuple):
    """Each report row's code among the distinct protein groups, runs and labels of a batch, and those values."""

    raws: list
    raw_rank: np.ndarray
    # The canonical memberships, sorted; a row without one has key -1.
    keys: list
    row_key: np.ndarray
    run_rank: np.ndarray
    run_names: list
    label_rank: np.ndarray
    labels: list


def _batch_codes(report: pa.Table, channel_col: str | None) -> _BatchCodes | None:
    """The codes of the *report* rows of a batch; None when no row names a protein group."""
    # Canonicalise each distinct producer representation once, not once per row.
    raw_rank, raws = _sorted_codes(report.column("pg_accessions"))
    canonical = [_canonical_pg_membership(raw) for raw in raws]
    keys = sorted(set(canonical) - {""})
    if not keys:
        return None
    key_index = {key: index for index, key in enumerate(keys)}
    row_key = np.array([key_index.get(key, -1) for key in canonical] + [-1], dtype=np.int64)[raw_rank]
    run_rank, run_names = _sorted_codes(report.column("run_file_name_clean"))
    if channel_col:
        label_rank, labels = _sorted_codes(report.column("channel_label"))
    else:
        label_rank, labels = np.zeros(report.num_rows, dtype=np.int64), ["LFQ"]
    return _BatchCodes(raws, raw_rank, keys, row_key, run_rank, run_names, label_rank, labels)


def _record_columns(
    schema: pa.Schema, report: pa.Table, groups: pa.Table, channels: pa.Table, codes: _BatchCodes, owner: np.ndarray
) -> dict[str, pa.Array]:
    """The fields of the pg records of *channels* but their quantities and additional scores.

    *groups* aggregates the report rows per protein group and run, and *owner* is the row of each record in it.
    """
    key = channels.column("_key").to_numpy()
    membership = [_membership_fields(k) for k in codes.keys]
    accessions = pa.array([members for members, _, _ in membership], schema.field("pg_accessions").type).take(key)
    decoys = np.array([decoy for _, decoy, _ in membership])[key]
    first_parts = [raw.split(";", 1)[0].strip() for raw in codes.raws]
    anchors = pa.array(
        [
            first_parts[leader] or membership[k][0][0]
            for leader, k in zip(groups.column("_leader").to_pylist(), groups.column("_key").to_numpy().tolist())
        ],
        pa.string(),
    )
    names = pc.split_pattern(_text(report.column("pg_names")).take(groups.column("_names_row")), ";").combine_chunks()
    genes = pc.split_pattern(_text(report.column("gg_accessions")).take(groups.column("_genes_row")), ";").combine_chunks()
    peptides_type = schema.field("peptides").type
    lengths = pc.list_value_length(accessions).to_numpy()
    peptide_count = np.repeat(np.maximum(groups.column("total_sequences").to_numpy()[owner], 1), lengths)

    def counts(name: str) -> pa.StructArray:
        struct_type = schema.field(name).type
        children = [pa.array(groups.column(f.name).to_numpy()[owner], f.type) for f in struct_type]
        known = groups.column(f"{name}_known").to_numpy()[owner]
        return pa.StructArray.from_arrays(children, fields=list(struct_type), mask=pa.array(decoys | ~known))

    return {
        "pg_accessions": accessions,
        "pg_names": names.take(owner).cast(schema.field("pg_names").type),
        "gg_accessions": genes.take(owner).cast(schema.field("gg_accessions").type),
        # Gene symbols serve as both accession and name
        "gg_names": genes.take(owner).cast(schema.field("gg_names").type),
        "gg_qvalue": channels.column("gg_qvalue").combine_chunks(),
        "anchor_protein": anchors.take(owner),
        "grouped_runs": _lists(
            schema.field("grouped_runs").type,
            np.ones(len(key), dtype=np.int64),
            pa.array(codes.run_names, pa.string()).take(channels.column("_run").to_numpy()),
        ),
        "global_qvalue": channels.column("global_qvalue").combine_chunks(),
        "pg_qvalue": channels.column("pg_qvalue").combine_chunks(),
        "is_decoy": pa.array(decoys),
        "contaminant": pa.array([contaminant for _, _, contaminant in membership]).take(key),
        "peptides": _lists(
            peptides_type,
            lengths,
            _structs(peptides_type.value_type, accessions.flatten(), pa.array(peptide_count, pa.int32())),
        ),
        "peptide_counts": counts("peptide_counts"),
        "feature_counts": counts("feature_counts"),
    }
