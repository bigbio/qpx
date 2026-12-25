"""CDAP PG adapter -- aggregate features into protein groups per quantification unit.

Reads the ``feature.parquet`` written by :class:`CdapFeatureAdapter` and rolls
features up to ``(protein group, unit)``, where a unit is the set of fraction
runs of one plex or sample.  Reporter-ion or LFQ intensities are summed across
the contributing features per channel; the peptide / feature counts and score
summaries follow the QPX :class:`PgSchema`.
"""

from __future__ import annotations

import re
from collections import defaultdict
from typing import Optional

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.cdap.base_adapter import CdapBaseAdapter
from qpx.converters.columnar import BatchColumns
from qpx.core.lazy_pandas import pd
from qpx.writers.pg import PgWriter

_UNIT_SEPARATOR = "\t"
_FRACTION_SUFFIX = re.compile(r"_fr?\d+$", re.IGNORECASE)


def units_from_fraction_names(runs: list[str]) -> dict[str, list[str]]:
    """Group runs by name, without their ``_fNN`` suffix: CPTAC's fractions of one plex."""
    groups: dict[str, list[str]] = defaultdict(list)
    for run in sorted(runs):
        groups[_FRACTION_SUFFIX.sub("", run)].append(run)
    return {run: members for members in groups.values() for run in members}


class CdapPgAdapter(CdapBaseAdapter):
    """Convert CDAP-derived feature.parquet into pg.parquet."""

    def convert(
        self,
        feature_path: str,
        output_path: str,
        chunksize: int = 100_000,
        creator: str = "cdap",
        run_units: Optional[dict[str, list[str]]] = None,
    ) -> None:
        """Aggregate the given feature parquet into protein groups per unit.

        ``run_units`` maps a run to the runs of its quantification unit (from PDC
        metadata or an SDRF). Runs it does not name are grouped by their ``_fNN``
        suffix; a run without one is its own unit.
        """
        self._load_parquet("features", feature_path)
        actual_cols = self.get_table_columns("features")
        required = {"anchor_protein", "run_file_name", "pg_accessions"}
        missing = required - set(actual_cols)
        if missing:
            raise ValueError(f"feature.parquet missing columns: {sorted(missing)}")

        runs = [row[0] for row in self._conn.execute("SELECT DISTINCT run_file_name FROM features").fetchall()]
        known = run_units or {}
        units = {**units_from_fraction_names([run for run in runs if run not in known]), **known}
        self._conn.register(
            "run_units",
            pd.DataFrame({"run_file_name": runs, "unit_runs": [_UNIT_SEPARATOR.join(sorted(units[run])) for run in runs]}),
        )
        sql = self._build_aggregation_sql()
        self.logger.info("Transforming CDAP protein groups ...")
        with PgWriter(output_path, creator=creator) as writer:
            schema = writer.record_schema
            for batch in self._query_batched(sql, chunksize):
                table = self._pg_table(batch, schema)
                if table is not None:
                    writer.write_record_table(table)

        self.logger.info("CDAP PG conversion complete -> %s", output_path)

    # ------------------------------------------------------------------
    # SQL aggregation
    # ------------------------------------------------------------------

    @staticmethod
    def _build_aggregation_sql() -> str:
        """Build a query that aggregates features per (protein group, unit).

        The group key is the FULL protein-group membership (the sorted set of
        ``pg_accessions`` accessions), not the leading ``anchor_protein``.
        Keying on the leader alone collapsed two genuinely distinct groups that
        share a leading protein (e.g. ``P1;P2`` and ``P1;P3``) into one, and
        filed shared peptides under whichever accession happened to be listed
        first. This mirrors the pg-identity fix (bigbio/qpx#240) that keys
        ``pg_id`` on ``pg_accessions``; ``anchor_protein`` stays a descriptive
        leader selected deterministically.

        An aggregate takes its rows in no fixed order: each group lists its
        features in ``feature_id`` order, which the summed intensities and the
        order of labels, accessions and scores follow, and the groups come out
        in the order of their keys.
        """
        return (
            "WITH keyed AS (\n"
            "    SELECT\n"
            "        *,\n"
            "        COALESCE(\n"
            "            array_to_string(\n"
            "                list_sort(list_distinct(list_transform(pg_accessions, lambda x: x.accession))), ';'\n"
            "            ),\n"
            "            anchor_protein\n"
            "        ) AS pg_membership_key\n"
            "    FROM features\n"
            ")\n"
            "SELECT\n"
            "    min(anchor_protein) AS anchor_protein,\n"
            "    unit_runs,\n"
            "    any_value(is_decoy) AS any_decoy,\n"
            "    bool_and(is_decoy) AS all_decoy,\n"
            "    count(*) AS feature_count,\n"
            "    count(DISTINCT sequence) AS unique_sequence_count,\n"
            "    count(DISTINCT peptidoform) AS unique_peptidoform_count,\n"
            "    list(intensities ORDER BY feature_id) AS intensities_per_feature,\n"
            "    list(pg_accessions ORDER BY feature_id) AS pg_accessions_per_feature,\n"
            "    list(additional_scores ORDER BY feature_id) AS additional_scores_per_feature\n"
            "FROM keyed JOIN run_units USING (run_file_name)\n"
            "GROUP BY pg_membership_key, unit_runs\n"
            "ORDER BY pg_membership_key, unit_runs"
        )

    # ------------------------------------------------------------------
    # Transformation
    # ------------------------------------------------------------------

    def _pg_table(self, batch: pa.RecordBatch, schema: pa.Schema) -> Optional[pa.Table]:
        """The protein groups of one aggregation batch, built column by column on *schema*; None when none has a leader.

        A group's channels come in the order its features first list them, each
        summed over its features in their order, and null when none of them has
        a signal there. Its accessions are its leader and then those of its
        features, in their order, each once. Each score is the best of its
        features, by the ``higher_better`` of the first of them.
        """
        anchors = batch.column("anchor_protein")
        led = pc.fill_null(pc.not_equal(anchors, ""), False)
        if not pc.all(led).as_py():
            batch = batch.filter(led)
            if not batch.num_rows:
                return None
        columns = BatchColumns(batch, schema)
        anchors = batch.column("anchor_protein")
        columns["anchor_protein"] = anchors
        accessions = _accession_lists(anchors, batch.column("pg_accessions_per_feature"), columns.types["pg_accessions"])
        columns["pg_accessions"] = accessions
        columns["pg_names"] = accessions
        columns.distinct(("grouped_runs",), ["unit_runs"], lambda row: (row["unit_runs"].split(_UNIT_SEPARATOR),))
        columns["intensities"] = _summed_intensities(batch.column("intensities_per_feature"), columns.types["intensities"])
        scores = _best_scores(batch.column("additional_scores_per_feature"), columns.types["additional_scores"])
        columns["additional_scores"] = scores
        self._discovered_scores.update(pc.unique(pc.struct_field(pc.list_flatten(scores), "score_name")).to_pylist())
        columns["is_decoy"] = batch.column("all_decoy")
        columns["contaminant"] = pa.repeat(False, batch.num_rows)
        unique_sequences = batch.column("unique_sequence_count").cast(pa.int32())
        features = batch.column("feature_count").cast(pa.int32())
        peptide = pa.StructArray.from_arrays([anchors, unique_sequences], fields=list(columns.types["peptides"].value_type))
        columns["peptides"] = pa.ListArray.from_arrays(pa.array(np.arange(batch.num_rows + 1), pa.int32()), peptide)
        columns["peptide_counts"] = pa.StructArray.from_arrays(
            [unique_sequences, features], fields=list(columns.types["peptide_counts"])
        )
        columns["feature_counts"] = pa.StructArray.from_arrays(
            [batch.column("unique_peptidoform_count").cast(pa.int32()), features], fields=list(columns.types["feature_counts"])
        )
        return columns.table()


def _entries(lists: pa.Array) -> tuple[pa.Array, np.ndarray]:
    """The entries of the per-feature lists of each group in *lists*, in order, and the group of each.

    Null and empty lists hold none, and null entries are dropped.
    """
    features = pc.list_flatten(lists)
    entries = pc.list_flatten(features)
    groups = pc.list_parent_indices(lists).to_numpy()[pc.list_parent_indices(features).to_numpy()]
    valid = entries.is_valid().to_numpy(zero_copy_only=False)
    return entries.filter(valid), groups[valid]


def _first_pairs(groups: np.ndarray, keys: pa.Array) -> tuple[np.ndarray, np.ndarray, pa.Array]:
    """The distinct (group, key) pairs of entries, in group order and then in the order they first appear.

    Returns each entry's pair, the first entry of each pair and the keys' dictionary codes' values.
    """
    encoded = pc.dictionary_encode(keys)
    codes = encoded.indices.to_numpy().astype(np.int64)
    pairs, first, inverse = np.unique(groups * len(encoded.dictionary) + codes, return_index=True, return_inverse=True)
    order = np.lexsort((first, pairs // max(len(encoded.dictionary), 1)))
    rank = np.empty(len(order), dtype=np.int64)
    rank[order] = np.arange(len(order))
    return rank[inverse.reshape(-1)], first[order], encoded.dictionary


def _lists_of(groups: np.ndarray, num_rows: int, values: pa.Array, kind: pa.ListType) -> pa.Array:
    """*values*, each of the group in *groups*, as one list per group of *num_rows*; null for a group without any."""
    counts = np.bincount(groups, minlength=num_rows)
    offsets = pa.array(np.concatenate([[0], np.cumsum(counts)]), type=pa.int32())
    return pa.ListArray.from_arrays(offsets, values, type=kind, mask=pa.array(counts == 0))


def _summed_intensities(lists: pa.Array, kind: pa.ListType) -> pa.Array:
    """Each group's channels with their intensities summed over its features in order; null for a group without any."""
    lists = lists.combine_chunks() if isinstance(lists, pa.ChunkedArray) else lists
    entries, groups = _entries(lists)
    labels = pc.struct_field(entries, "label")
    labelled = labels.is_valid().to_numpy(zero_copy_only=False)
    entries, groups, labels = entries.filter(labelled), groups[labelled], labels.filter(labelled)
    pairs, first, _ = _first_pairs(groups, labels)
    values = pc.struct_field(entries, "intensity")
    measured = values.is_valid().to_numpy(zero_copy_only=False)
    totals = np.zeros(len(first))
    # Added one by one in the order of the entries, as a running sum of each pair.
    np.add.at(totals, pairs[measured], values.filter(measured).to_numpy().astype(np.float64))
    summed = np.zeros(len(first), dtype=bool)
    summed[pairs[measured]] = True
    entry_type = kind.value_type
    channel = pa.StructArray.from_arrays(
        [
            labels.take(pa.array(first)),
            pa.array(np.where(summed, totals, np.nan), from_pandas=True).cast(entry_type["intensity"].type),
        ]
        + [pa.nulls(len(first), field.type) for field in list(entry_type)[2:]],
        fields=list(entry_type),
    )
    return _lists_of(groups[first], len(lists), channel, kind)


def _accession_lists(anchors: pa.Array, lists: pa.Array, kind: pa.ListType) -> pa.Array:
    """Each group's leader and then the accessions of its features, in order, each once."""
    lists = lists.combine_chunks() if isinstance(lists, pa.ChunkedArray) else lists
    anchors = anchors.combine_chunks() if isinstance(anchors, pa.ChunkedArray) else anchors
    entries, groups = _entries(lists)
    accessions = pc.struct_field(entries, "accession")
    named = pc.fill_null(pc.not_equal(accessions, ""), False).to_numpy(zero_copy_only=False)
    accessions, groups = accessions.filter(named), groups[named]
    # The leader goes before the group's other accessions: its position is -1.
    order = np.lexsort(
        (np.concatenate([np.full(len(anchors), -1), np.arange(len(groups))]), np.concatenate([np.arange(len(anchors)), groups]))
    )
    listed = pa.concat_arrays([anchors.cast(accessions.type), accessions]).take(pa.array(order))
    owners = np.concatenate([np.arange(len(anchors)), groups])[order]
    _, first, _ = _first_pairs(owners, listed)
    return _lists_of(owners[first], len(anchors), listed.take(pa.array(first)), kind)


def _best_scores(lists: pa.Array, kind: pa.ListType) -> pa.Array:
    """Each group's scores, one per name in the order its features first list them: the best of its features' values.

    The best is the highest for a ``higher_better`` score and the lowest otherwise,
    by the flag of the first value; null for a group without any score.
    """
    lists = lists.combine_chunks() if isinstance(lists, pa.ChunkedArray) else lists
    entries, groups = _entries(lists)
    names = pc.struct_field(entries, "score_name")
    values = pc.struct_field(entries, "score_value")
    scored = (names.is_valid().to_numpy(zero_copy_only=False)) & values.is_valid().to_numpy(zero_copy_only=False)
    entries, groups = entries.filter(scored), groups[scored]
    names, values = names.filter(scored), values.filter(scored).to_numpy().astype(np.float64)
    pairs, first, _ = _first_pairs(groups, names)
    higher = pc.struct_field(entries, "higher_better").take(pa.array(first))
    highest = pc.fill_null(higher, False).to_numpy(zero_copy_only=False)
    best = values[first].copy()
    up = highest[pairs]
    np.maximum.at(best, pairs[up], values[up])
    np.minimum.at(best, pairs[~up], values[~up])
    entry_type = kind.value_type
    score = pa.StructArray.from_arrays(
        [
            names.take(pa.array(first)),
            pa.array(best).cast(entry_type["score_value"].type),
            higher.cast(entry_type["higher_better"].type),
        ],
        fields=list(entry_type),
    )
    return _lists_of(groups[first], len(lists), score, kind)
