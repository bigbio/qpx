"""MaxQuant Feature adapter -- evidence.txt to feature.parquet.

Loads ``evidence.txt`` into DuckDB, optionally merges SDRF for sample
mapping and TMT channels, transforms into ``FeatureSchema``, and writes
through ``FeatureWriter``.

Key schema changes:
    - ``reference_file_name`` -> ``run_file_name``
    - ``precursor_charge`` (int32) -> ``charge`` (int16)
    - ``is_decoy`` (int32, 0/1) -> ``is_decoy`` (bool)
    - ``scan`` (string) -> ``scan`` (list<int32>)
    - ``start_ion_mobility``/``stop_ion_mobility`` -> ``ion_mobility_start``/``ion_mobility_stop``
    - Intensities struct: ``{sample_accession, channel, intensity}`` ->
      ``{label, intensity}``
"""

from __future__ import annotations

import logging
from concurrent.futures import Executor
from typing import Callable, Optional

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from qpx.converters.base import resolve_columns
from qpx.converters.columnar import (
    BatchColumns,
    by_distinct,
    entry_lists,
    floats,
    matrix,
    optional_int,
    scan_lists,
    taken,
)
from qpx.converters.localization import localize_modifications
from qpx.converters.mappings import get_field_mappings
from qpx.converters.maxquant.base_adapter import MaxQuantBaseAdapter
from qpx.converters.maxquant.constants import (
    localization_columns,
    localization_sites,
    to_proforma,
)
from qpx.converters.maxquant.evidence_fields import LOADED_EVIDENCE_COLUMN, identification_type
from qpx.converters.maxquant.intensities import intensity_columns, label_quantities, lfq_quantities, reporter_quantities
from qpx.converters.maxquant.protein_fields import group_ids
from qpx.converters.maxquant.silac import identified_states, multiplet_labels, ratio_letters
from qpx.converters.ptm import from_proforma
from qpx.converters.utils import mq_flag_to_bool
from qpx.core.engine import _command_resources, release_freed_memory
from qpx.core.files import run_file_stem
from qpx.core.lazy_pandas import pd
from qpx.core.sql import sql_build, validate_identifier
from qpx.writers.encoding import ROW_GROUP_ROWS
from qpx.writers.feature import FeatureWriter

logger = logging.getLogger(__name__)

# Derive field map from central mappings
_FEATURE_MAP = get_field_mappings("maxquant", "feature")

_EVIDENCE_DEDUP_SQL = """
            SELECT *$evidence_ids
            FROM evidence
            QUALIFY ROW_NUMBER() OVER (
                PARTITION BY $partition_by
                ORDER BY $order_by
            ) = 1
            ORDER BY $partition_by
            """

# Without a memory cap, the window ranks the identity and preference columns only and the kept rows are joined
# back by rowid, so DuckDB does not hold every evidence column twice for the window and the sort. The join's
# hash table and the sort do not fit the small share --max-memory can give each table, where the window over
# every column above spills. A connection the caller passes may have a cap, and one the adapter opens takes the
# command's (see duckdb_defaults).
_EVIDENCE_KEY_DEDUP_SQL = """
            WITH kept AS (
                SELECT rowid AS __kept_row$evidence_ids
                FROM evidence
                QUALIFY ROW_NUMBER() OVER (
                    PARTITION BY $partition_by
                    ORDER BY $order_by
                ) = 1
            )
            SELECT evidence.*$kept_ids
            FROM evidence JOIN kept ON evidence.rowid = kept.__kept_row
            ORDER BY $partition_by
            """

# Evidence ids collapsed into each kept evidence row.
_EVIDENCE_IDS = "__evidence_ids"

# Producer-specific feature identity composite (bigbio/qpx#229). MaxQuant reports
# an RT window per feature, so its measured key uses rt_start/rt_stop (both in
# feature.yaml) rather than a single rt. Passed to FeatureWriter so feature_id
# hashes exactly these columns instead of the schema default.
_FEATURE_IDENTITY_COMPOSITE = ("peptidoform", "charge", "run_file_name", "rt_start", "rt_stop", "scan")

_SECONDS_PER_MINUTE = 60.0
_SCORE_NAMES = ("andromeda_score", "andromeda_delta_score")


def _state_bit(state) -> int:
    """The bit of a row's own SILAC labeling state; none without one."""
    return 1 << int(state) if pd.notna(state) and state >= 0 else 0


class MaxQuantFeatureAdapter(MaxQuantBaseAdapter):  # pylint: disable=too-many-instance-attributes
    """Convert MaxQuant ``evidence.txt`` to ``feature.parquet``.

    Usage::

        with MaxQuantFeatureAdapter() as adapter:
            adapter.convert(
                evidence_path="evidence.txt",
                output_path="feature.parquet",
                sdrf_path="sdrf.tsv",
            )
    """

    def __init__(
        self,
        duckdb_memory: str | None = None,
        duckdb_threads: int | None = None,
        conn: duckdb.DuckDBPyConnection | None = None,
    ):
        super().__init__(
            duckdb_memory=duckdb_memory,
            duckdb_threads=duckdb_threads,
            conn=conn,
        )
        self._key_dedup = conn is None and not (duckdb_memory or _command_resources.get("memory_limit"))
        self._warned_tmt_channels: set[str] = set()
        # Canonical labels the SDRF assigns a sample, per run file stem.
        self._run_labels: dict[str, set[str]] = {}
        # evidence.txt ``id`` -> feature_id, filled when ``convert`` links evidence.
        self.evidence_feature_ids: dict[int, int] = {}
        # SILAC: evidence ``id`` -> labeling states identified by MS/MS.
        self._states_by_evidence: dict[int, list[int]] = {}
        # The batch's ``<mod> Probabilities`` columns and their modification names.
        self._localization_columns: list[tuple[str, str]] = []
        # proteinGroups.txt columns pg_accessions/anchor_protein are read from
        # when groups come from proteinGroups.txt (see get_resolved_columns).
        self._group_columns: dict[str, str] = {}
        # peptides.txt ``id`` of the peptides it does not find unique to a single protein of the FASTA.
        self._shared_peptides: frozenset = frozenset()

    def get_resolved_columns(self) -> dict[str, str]:
        """QPX field -> source column, as recorded in ontology.parquet.

        With proteinGroups.txt, groups come from it, through ``Protein group IDs`` or
        a leader it resolves, so ``pg_accessions`` and ``anchor_protein`` are read
        from the columns the pg view also maps (``Protein IDs``, ``Majority protein
        IDs``), not from ``Leading proteins`` / ``Leading razor protein``.
        """
        return {**super().get_resolved_columns(), **self._group_columns}

    def convert(
        self,
        evidence_path: str,
        output_path: str,
        sdrf_path: Optional[str] = None,
        protein_groups_path: Optional[str] = None,
        chunksize: int = 500_000,
        creator: str = "maxquant",
        link_evidence: bool = False,
        loaded: Optional[Callable[[dict[str, list[str]]], None]] = None,
        converted: Optional[Callable[[dict], None]] = None,
        pool: Optional[Executor] = None,
        peptides_path: Optional[str] = None,
    ) -> None:
        """Run the evidence.txt -> feature.parquet conversion.

        For SILAC, the ``msms.txt`` beside *evidence_path* gives the labeling
        state of every MS/MS for ``identified_labels``.

        Args:
            evidence_path: Path to MaxQuant ``evidence.txt``.
            output_path: Destination Parquet path.
            sdrf_path: Optional SDRF file for sample/channel mapping.
            protein_groups_path: Optional ``proteinGroups.txt``. With it, each
                feature takes the group its ``Protein group IDs`` name (the
                razor group for a shared peptide): the group's full membership
                in ``pg_accessions``, its representative in ``anchor_protein``,
                ``unique``, ``pg_global_qvalue`` and gene names. Without it,
                ``pg_accessions`` falls back to ``Leading proteins``.
            chunksize: Rows per batch.
            creator: Creator tag in Parquet metadata.
            link_evidence: Record each evidence ``id``'s feature_id in
                :attr:`evidence_feature_ids`, for linking msms.txt PSMs.
            loaded: Called with :meth:`experiment_runs` once the evidence is loaded, before any feature is converted.
            converted: Called with :attr:`evidence_feature_ids` once every feature is converted,
                before the feature file is closed.
            pool: Builds the protein group maps on it while the evidence loads.
            peptides_path: Optional ``peptides.txt``, whose ``Unique (Proteins)`` ``no`` makes a feature of the
                peptide (``Peptide ID``) not ``unique``."""
        self.evidence_feature_ids.clear()
        # Track which dropped-TMT-channel warnings have already been emitted so
        # the message is logged once, not once per batch.
        self._warned_tmt_channels.clear()

        maps_built = pool.submit(self._build_protein_group_maps, protein_groups_path) if pool else None
        self._shared_peptides = self._peptides_not_unique(peptides_path)
        # Step 1: Load evidence into DuckDB
        self._load_evidence(evidence_path)
        if loaded:
            loaded(self.experiment_runs())

        # Step 2: Resolve column mappings against actual input columns
        actual_cols = {
            c[0]
            for c in self._conn.execute(
                "SELECT column_name FROM information_schema.columns WHERE table_name='evidence'"
            ).fetchall()
        }
        self._resolved = resolve_columns(_FEATURE_MAP, actual_cols)

        # Step 3: Load the experiment type, isobaric channels, SILAC labels and fixed modifications
        channels = self._load_labels(sdrf_path, evidence_path, actual_cols)

        # Step 3b: Build lookup maps from proteinGroups.txt
        pg_maps = maps_built.result() if maps_built else self._build_protein_group_maps(protein_groups_path)
        # With proteinGroups.txt the groups come from it, through Protein group IDs or a leader it resolves.
        self._group_columns = pg_maps.get("columns", {})

        # Step 4: Stream and transform
        self.logger.info("Transforming MaxQuant features ...")
        evidence_query = self._deduplicated_evidence_query(actual_cols)

        with FeatureWriter(
            output_path,
            creator=creator,
            identity_composite=_FEATURE_IDENTITY_COMPOSITE,
            struct_tables="maxquant",
            batch_size=ROW_GROUP_ROWS,
        ) as writer:
            schema = writer.record_schema
            for batch in self._evidence_batches(evidence_query, chunksize):
                feature_ids = writer.write_record_table(self._feature_table(batch, channels, pg_maps, schema))
                if link_evidence:
                    self._link_evidence(batch, feature_ids)
            writer.flush()
            if converted:
                converted(self.evidence_feature_ids)

        self.logger.info(f"MaxQuant feature conversion complete -> {output_path}")

    def _peptides_not_unique(self, peptides_path: Optional[str]) -> frozenset:
        """The ``id`` of every peptides.txt peptide whose ``Unique (Proteins)`` is ``no``; none without the file."""
        if not peptides_path:
            return frozenset()
        with self._conn.cursor() as conn:
            rows = conn.execute(
                "SELECT id FROM read_csv($1, delim='\t', header=true, all_varchar=true) WHERE \"Unique (Proteins)\" = 'no'",
                [peptides_path],
            ).fetchall()
        return frozenset(int(peptide_id) for (peptide_id,) in rows)

    def _evidence_batches(self, evidence_query: str, chunksize: int):
        """Yield the batches of *evidence_query*, returning DuckDB's freed memory once it is no longer needed."""
        for index, batch in enumerate(self._query_batched(evidence_query, chunksize, ROW_GROUP_ROWS)):
            if index == 0:
                # The window and sort behind the first batch are done: return their memory before converting.
                release_freed_memory()
            yield batch
        # The query is drained: return its memory before the last row group and the pepmap.
        release_freed_memory()

    def _load_labels(self, sdrf_path: Optional[str], evidence_path: str, columns: set[str]) -> list[tuple[str, int]]:
        """Load the SDRF run labels, SILAC labels and fixed modifications; return the isobaric channels."""
        self._run_labels, experiment_type, channels = self.load_sdrf(sdrf_path, columns)
        self._multiplet = multiplet_labels(ratio_letters(columns), self._run_labels, experiment_type)
        self._states_by_evidence = identified_states(self._conn, columns, evidence_path) if self._multiplet else {}
        self._fixed = self._fixed_mods(sdrf_path, evidence_path)
        if not channels and any(column.startswith("Reporter intensity") for column in columns):
            logger.warning(
                "evidence.txt has reporter intensity columns but no SDRF declares the channels; "
                "features carry the MS1 intensity only"
            )
        return channels

    def _link_evidence(self, batch: pa.RecordBatch, feature_ids: pa.ChunkedArray) -> None:
        """Map every evidence ``id`` behind the batch's features, collapsed duplicates included."""
        evidence, rows = self._evidence_ids(batch)
        if evidence is None:
            return
        present = evidence.notna().to_numpy()
        ids = feature_ids.take(pa.array(rows[present])).to_pylist()
        self.evidence_feature_ids.update(zip(map(int, evidence[present].tolist()), ids))

    @staticmethod
    def _evidence_ids(batch: pa.RecordBatch) -> tuple[Optional[pd.Series], Optional[np.ndarray]]:
        """The evidence ids behind the batch's features, as pandas reads them, and the row of each; None without ids."""
        if _EVIDENCE_IDS in batch.schema.names:
            lists = batch.column(_EVIDENCE_IDS)
            return pc.list_flatten(lists).to_pandas(), pc.list_parent_indices(lists).to_numpy()
        if "id" in batch.schema.names:
            return batch.column("id").to_pandas(), np.arange(batch.num_rows)
        return None, None

    def _identified_label_lists(self, batch: pa.RecordBatch, kind: pa.DataType) -> pa.Array:
        """Labels of the SILAC partners identified by MS/MS; null where no labeling state is known.

        A feature's states are those of the evidence rows behind it (see
        identified_states), else the row's own ``Labeling State``.
        """
        if self._states_by_evidence:
            masks = np.zeros(batch.num_rows, dtype=np.int64)
            evidence, rows = self._evidence_ids(batch)
            if evidence is not None:
                present = evidence.notna().to_numpy()
                bits = [
                    sum(1 << state for state in self._states_by_evidence.get(evidence_id, ()))
                    for evidence_id in map(int, evidence[present].tolist())
                ]
                np.bitwise_or.at(masks, rows[present], np.array(bits, dtype=np.int64))
        else:
            inverse, bits = by_distinct(batch, ["Labeling State"], lambda row: _state_bit(row.get("Labeling State")))
            masks = np.array(bits, dtype=np.int64)[inverse]
        letters = list(self._multiplet)
        distinct, inverse = np.unique(masks, return_inverse=True)
        labels = [
            [self._multiplet[letters[state]] for state in range(mask.bit_length()) if mask >> state & 1] or None
            for mask in distinct.tolist()
        ]
        return taken(labels, inverse, kind)

    def _deduplicated_evidence_query(self, actual_cols: set[str]) -> str:
        """Collapse rows that share the feature identity, preferring identified evidence.

        The partition key mirrors ``_FEATURE_IDENTITY_COMPOSITE`` -- the columns
        ``feature_id`` is hashed from -- so rows resolving to the same
        ``feature_id`` collapse to one. The previous key partitioned on
        ``Calibrated retention time`` (which is *not* part of the identity), so
        identity-equal rows differing only in calibrated RT survived as
        duplicate primary keys. Only identity columns actually present are used;
        a missing column narrows the partition rather than degrading to a
        no-dedup ``SELECT * FROM evidence`` (which would let MBR duplicates
        through).
        """
        # Map each identity-composite field to its resolved MaxQuant column.
        # "Modified sequence" stands in for ``peptidoform`` (a deterministic
        # function of it); the remaining fields match the composite directly.
        identity_field_columns = [
            self._resolved.get("modified_sequence", "Modified sequence"),
            self._resolved.get("charge", "Charge"),
            self._resolved.get("run_file_name", "Raw file"),
            self._resolved.get("rt_start", "Calibrated retention time start"),
            self._resolved.get("rt_stop", "Calibrated retention time finish"),
            self._resolved.get("scan", "MS/MS scan number"),
        ]
        identity_columns = [column for column in identity_field_columns if column in actual_cols]
        if not identity_columns:
            return "SELECT * FROM evidence"

        partition_by = ", ".join(validate_identifier(column) for column in identity_columns)
        order_by = []
        if "Type" in actual_cols:
            type_column = validate_identifier("Type")
            order_by.append(
                sql_build(
                    "CASE WHEN UPPER(TRIM(CAST($type_column AS VARCHAR))) = 'MULTI-MATCH' THEN 1 ELSE 0 END",
                    type_column=type_column,
                )
            )
        pep_column = self._resolved.get("posterior_error_probability", "PEP")
        if pep_column in actual_cols:
            order_by.append(
                sql_build("TRY_CAST($pep_column AS DOUBLE) ASC NULLS LAST", pep_column=validate_identifier(pep_column))
            )
        if "id" in actual_cols:
            order_by.append(
                sql_build(
                    "TRY_CAST($id_column AS BIGINT) ASC NULLS LAST",
                    id_column=validate_identifier("id"),
                )
            )
        if not order_by:
            # No preference columns present; keep an arbitrary-but-stable row.
            order_by.append("1")

        # Every evidence id a kept row stands for, so msms ``Evidence ID`` can resolve to the feature.
        evidence_ids = (
            f", LIST(TRY_CAST({validate_identifier('id')} AS BIGINT)) OVER (PARTITION BY {partition_by}) AS {_EVIDENCE_IDS}"
            if "id" in actual_cols
            else ""
        )
        return sql_build(
            _EVIDENCE_KEY_DEDUP_SQL if self._key_dedup else _EVIDENCE_DEDUP_SQL,
            evidence_ids=evidence_ids,
            kept_ids=f", kept.{_EVIDENCE_IDS}" if evidence_ids else "",
            partition_by=partition_by,
            order_by=", ".join(order_by),
        )

    # ------------------------------------------------------------------
    # Data loading
    # ------------------------------------------------------------------

    def _load_evidence(self, path: str) -> None:
        """Load the evidence.txt columns the features read into DuckDB; the others are neither parsed nor held."""
        self._conn.execute(
            sql_build(
                "CREATE TABLE evidence AS SELECT COLUMNS(lambda c: $loaded) "
                "FROM read_csv_auto($1, delim='\t', header=true, auto_detect=true, null_padding=true)",
                loaded=LOADED_EVIDENCE_COLUMN,
            ),
            [path],
        )
        count = self._conn.execute("SELECT COUNT(*) FROM evidence").fetchall()[0][0]
        self.logger.info(f"Loaded {count:,} MaxQuant evidence rows")

    # ------------------------------------------------------------------
    # Transform
    # ------------------------------------------------------------------

    def _group_from_ids(self, row: dict, pg_maps: Optional[dict]) -> Optional[tuple]:
        """Resolve the row's protein group from ``Protein group IDs``, MaxQuant's own key.

        Returns ``(group, unique, group_unique)``, where ``group`` is a ``by_id``
        value, or ``None`` when the ids do not resolve (no proteinGroups.txt, no
        column, or ids it does not contain). A peptide in one group takes that group,
        is specific to it, and is unique when the group has a single protein and the
        peptide maps to it alone (:meth:`_maps_to_one`). A peptide shared by several
        groups takes the group MaxQuant assigned it to, the one whose leading protein
        is the ``Leading razor protein``, and is neither; when no single group
        matches, the group is unresolved (``(None, None, None)``).
        """
        by_id = pg_maps.get("by_id") if pg_maps else None
        if not by_id:
            return None
        ids = group_ids(row.get("Protein group IDs"))
        groups = [by_id[group_id] for group_id in ids if group_id in by_id]
        if not groups:
            return None
        if len(ids) == 1:
            return groups[0], len(groups[0]["accessions"]) == 1 and self._maps_to_one(row), True
        razor_group = self._razor_group(row, groups)
        return (razor_group, False, False) if razor_group else (None, None, None)

    def _razor_group(self, row: dict, groups: list[dict]) -> Optional[dict]:
        """The one group led by the row's ``Leading razor protein``, else the one containing it."""
        razor = next(iter(self._protein_list(row.get(self._resolved.get("anchor_protein", "Leading razor protein")))), "")
        matches = [group for group in groups if group["leader"] == razor]
        if len(matches) != 1:
            matches = [group for group in groups if razor in group["accessions"]]
        return matches[0] if len(matches) == 1 else None

    def _maps_to_one(self, row: dict) -> Optional[bool]:
        """Whether the peptide maps to one target protein: ``Proteins`` names one and peptides.txt does not say otherwise.

        ``Proteins`` lists the proteins MaxQuant associates with the peptide, while peptides.txt's
        ``Unique (Proteins)`` is unique to a single protein sequence of the FASTA, so a ``no`` there negates it.
        None without ``Proteins``.
        """
        if row.get("Peptide ID") in self._shared_peptides:
            return False
        proteins = row.get("Proteins")
        return len(set(self._targets(self._protein_list(proteins)))) == 1 if isinstance(proteins, str) else None

    def _group_from_leading_proteins(self, row: dict, pg_maps: Optional[dict]) -> tuple:
        """Fallback group for rows ``Protein group IDs`` cannot resolve: ``Leading proteins``.

        A single leader makes the peptide specific to its group. When that leader names one group of
        proteinGroups.txt, the feature takes that group, as ``Protein group IDs`` would give it; a peptide
        of several leaders takes the group its ``Leading razor protein`` names, and is neither unique nor
        specific to it. Without ``Leading proteins`` the group of the razor protein, if it belongs to one, is
        taken, and the peptide is specific to it when it maps to that protein alone; with neither the group is
        unresolved. Otherwise ``Leading proteins``, which holds one leader per group, is the group and
        its size is unknown: ``unique`` is whether the peptide maps to a single protein
        (:meth:`_maps_to_one`), else false for several leaders and unknown for one. The first of several
        leaders names no group of its own.
        """
        r = self._resolved
        pg_acc_list = self._protein_list(row.get(r.get("pg_accessions", "Leading proteins")))
        razor = next(iter(self._protein_list(row.get(r.get("anchor_protein", "Leading razor protein")))), "")
        anchor_protein = razor or next(iter(pg_acc_list), "")
        entry = self._lookup_pg_entry(pg_maps, pg_acc_list, razor or (anchor_protein if len(pg_acc_list) == 1 else ""))
        if entry is not None and len(pg_acc_list) == 1:
            return entry, len(entry["accessions"]) == 1 and self._maps_to_one(row), True
        if entry is not None and razor and len(pg_acc_list) > 1:
            return entry, False, False
        if entry is not None and not pg_acc_list:
            one = self._maps_to_one(row)
            return entry, len(entry["accessions"]) == 1 and one, one or None
        entry = entry or {}
        group = {"accessions": pg_acc_list, "anchor": anchor_protein, "qvalue": entry.get("qvalue"), "genes": entry.get("genes")}
        unique = self._maps_to_one(row) if pg_acc_list else None
        if unique is None and len(pg_acc_list) > 1:
            unique = False
        return group, unique, len(pg_acc_list) == 1 if pg_acc_list else None

    def _detect_ri_offset(self, columns) -> int:
        """Detect whether reporter intensity columns are 0-indexed or 1-indexed.

        MaxQuant versions and experiment configurations differ:
        - 0-indexed: ``Reporter intensity 0`` … ``Reporter intensity N-1``
        - 1-indexed: ``Reporter intensity 1`` … ``Reporter intensity N``

        Returns 0 or 1 accordingly.
        """
        col_set = set(columns)
        if "Reporter intensity 0" in col_set:
            return 0
        return 1

    def _warn_dropped_tmt_channels(self, columns, channels: list[tuple[str, int]], ri_offset: int) -> None:
        """Warn when the SDRF plex declares channels absent from evidence.txt.

        A ``Reporter intensity N`` column missing for a declared channel means
        that channel is silently dropped from every feature; surface it once.
        """
        col_set = set(columns)
        dropped = [
            (label, f"Reporter intensity {index + ri_offset}")
            for label, index in channels
            if f"Reporter intensity {index + ri_offset}" not in col_set
        ]
        if not dropped:
            return
        key = tuple(sorted(ch for ch, _ in dropped))
        if key in self._warned_tmt_channels:
            return
        self._warned_tmt_channels.add(key)
        logger.warning(
            "SDRF declares %d TMT/iTRAQ channel(s) with no matching reporter intensity "
            "column in evidence.txt; these channels are dropped from all features: %s",
            len(dropped),
            ", ".join(f"{ch} (expected {col})" for ch, col in dropped),
        )

    def _feature_table(
        self,
        batch: pa.RecordBatch,
        channels: list[tuple[str, int]],
        pg_maps: dict,
        schema: pa.Schema,
    ) -> pa.Table:
        """The features of one evidence.txt batch, built column by column on *schema*.

        Fields read from text columns are worked out once per distinct combination
        of those columns; the numbers are computed as arrays.
        """
        r = self._resolved
        names = batch.schema.names
        # Detect reporter intensity column indexing once per batch
        ri_offset = self._detect_ri_offset(names)
        # Warn (once) about SDRF channels with no reporter column in evidence.txt
        self._warn_dropped_tmt_channels(names, channels, ri_offset)
        self._localization_columns = localization_columns(names)
        columns = BatchColumns(batch, schema)
        calculated_mz = self._peptide_columns(columns)
        runs, run_fields = columns.distinct(
            ("run_file_name", "id_run_file_name", "identification_type", "is_decoy"),
            [r.get("run_file_name", "Raw file"), "Type", r.get("is_decoy", "Reverse")],
            self._run_fields,
        )
        self._protein_columns(columns, pg_maps)
        missed = r.get("missed_cleavages", "Missed cleavages")
        columns.distinct(("missed_cleavages",), [missed], lambda row: (optional_int(row.get(missed)),))
        columns["scan"] = scan_lists(batch, r.get("scan", "MS/MS scan number"), columns.types["scan"])
        columns.add_floats(self._feature_numbers(batch, calculated_mz))
        columns["additional_scores"] = self._feature_scores(batch, columns.types["additional_scores"])
        run_labels = [run[4] for run in run_fields]
        columns.update(self._intensity_columns(batch, channels, ri_offset, (run_labels, runs), columns.types))
        if self._multiplet:
            columns["identified_labels"] = self._identified_label_lists(batch, columns.types["identified_labels"])
        return columns.table()

    def _peptide_columns(self, columns: BatchColumns) -> np.ndarray:
        """Fill the peptide and charge fields of a batch's features; returns their theoretical m/z."""
        r = self._resolved
        peptides, peptide_values = columns.distinct(
            ("sequence", "peptidoform", "modifications", "modification_candidates"),
            [
                r.get("sequence", "Sequence"),
                r.get("modified_sequence", "Modified sequence"),
                *(column for column, _ in self._localization_columns),
            ],
            self._peptide_fields,
        )
        self._track_scores([{"modifications": peptide[2]} for peptide in peptide_values])
        charge = r.get("charge", "Charge")
        charges, charge_values = columns.distinct(("charge",), [charge], lambda row: (int(row.get(charge, 0)),))
        return self._precursor_mz(
            columns.batch,
            ([peptide[1] for peptide in peptide_values], peptides),
            ([value[0] for value in charge_values], charges),
            r.get("mass", "Mass"),
        )

    def _protein_columns(self, columns: BatchColumns, pg_maps: dict) -> None:
        """Fill the protein-group and gene fields of a batch's features."""
        r = self._resolved
        protein_columns = [
            "Protein group IDs",
            r.get("anchor_protein", "Leading razor protein"),
            r.get("pg_accessions", "Leading proteins"),
            "Proteins",
            r.get("gg_names", "Gene names"),
        ]
        if self._shared_peptides:
            protein_columns.append("Peptide ID")
        columns.distinct(
            ("pg_accessions", "anchor_protein", "unique", "is_group_unique", "pg_global_qvalue", "gg_names"),
            protein_columns,
            lambda row: self._evidence_protein_fields(row, pg_maps),
        )
        columns["gg_accessions"] = columns["gg_names"].cast(columns.types["gg_accessions"])

    def _feature_numbers(self, batch: pa.RecordBatch, calculated_mz: np.ndarray) -> dict[str, np.ndarray]:
        """The float fields of a batch's features, NaN for a missing value."""
        r = self._resolved
        mz = floats(batch, r.get("observed_mz", "m/z"))
        # MaxQuant's m/z shifted by the recalibrated mass error is the measured m/z.
        observed_mz = mz + mz * floats(batch, r.get("mass_error_ppm", "Mass error [ppm]")) * 1e-6
        with np.errstate(divide="ignore", invalid="ignore"):
            # Both m/z values must be positive for the error to be measurable.
            error = (observed_mz - calculated_mz) / calculated_mz * 1e6
        parent_ion_fraction = floats(batch, "PIF")
        return {
            "calculated_mz": calculated_mz,
            "observed_mz": observed_mz,
            "mass_error_ppm": np.where((calculated_mz > 0) & (observed_mz > 0), error, np.nan),
            "rt": floats(batch, r.get("rt", "Retention time")) * _SECONDS_PER_MINUTE,
            "rt_aligned": floats(batch, r.get("rt_aligned", "Calibrated retention time")) * _SECONDS_PER_MINUTE,
            "rt_start": floats(batch, r.get("rt_start", "Calibrated retention time start")) * _SECONDS_PER_MINUTE,
            "rt_stop": floats(batch, r.get("rt_stop", "Calibrated retention time finish")) * _SECONDS_PER_MINUTE,
            "posterior_error_probability": floats(batch, r.get("posterior_error_probability", "PEP")),
            "ion_mobility": floats(batch, r.get("ion_mobility", "1/K0")),
            "ccs": floats(batch, "CCS"),
            "match_score": floats(batch, "Match score"),
            "match_qvalue": floats(batch, "Match q-value"),
            "match_rt_delta": floats(batch, "Match time difference") * _SECONDS_PER_MINUTE,
            "match_mz_delta": floats(batch, "Match m/z difference"),
            # MaxQuant writes 0 when it did not compute the fraction: an identified precursor has some signal.
            "parent_ion_fraction": np.where(parent_ion_fraction == 0, np.nan, parent_ion_fraction),
        }

    def _feature_scores(self, batch: pa.RecordBatch, score_type: pa.DataType) -> pa.Array:
        """The Andromeda scores of a batch's features as ``additional_scores``; the score names found are noted."""
        r = self._resolved
        scores = matrix(
            [floats(batch, r.get("andromeda_score", "Score")), floats(batch, r.get("andromeda_delta_score", "Delta score"))],
            batch.num_rows,
        )
        scored = ~np.isnan(scores)
        self._discovered_scores.update(name for name, seen in zip(_SCORE_NAMES, scored.any(axis=0)) if seen)
        return entry_lists(
            score_type,
            scored,
            {"score_name": np.array(_SCORE_NAMES, dtype=object), "score_value": scores, "higher_better": np.ones(2, dtype=bool)},
        )

    def _peptide_fields(self, row: dict) -> tuple:
        """``sequence``, ``peptidoform``, ``modifications`` and ``modification_candidates`` of an evidence row."""
        r = self._resolved
        sequence = str(row.get(r.get("sequence", "Sequence"), ""))
        peptidoform = to_proforma(str(row.get(r.get("modified_sequence", "Modified sequence"), "")), self._fixed)
        _, modifications = from_proforma(peptidoform, sequence) if peptidoform else (None, None)
        sites = localization_sites(row, self._localization_columns, sequence)
        modifications, candidates = localize_modifications(modifications, sequence, sites)
        return sequence, peptidoform, modifications, candidates

    def _run_fields(self, row: dict) -> tuple:
        """The run, run of identification, identification type, decoy flag and SDRF labels of an evidence row."""
        r = self._resolved
        run_file_name = str(row.get(r.get("run_file_name", "Raw file"), ""))
        # MBR detection: Type == "MULTI-MATCH" means transferred (MBR) feature
        evidence_type = str(row.get("Type", "")).strip().upper()
        return (
            run_file_name,
            None if evidence_type == "MULTI-MATCH" else run_file_name,
            identification_type(evidence_type),
            mq_flag_to_bool(row.get(r.get("is_decoy", "Reverse"), "")),
            self._run_labels.get(run_file_stem(run_file_name)),
        )

    def experiment_runs(self) -> dict[str, list[str]]:
        """Each MaxQuant *Experiment* of the converted evidence and its raw files, as :meth:`_experiment_runs` maps them."""
        return self._experiment_runs("evidence")

    def write_pepmap(self, output_path: str) -> bool:
        """Write every protein ``Proteins`` lists for each target peptidoform of the converted evidence, without decoys."""
        columns = self.get_table_columns("evidence")
        r = self._resolved
        sequence, modified = r.get("sequence", "Sequence"), r.get("modified_sequence", "Modified sequence")
        if "Proteins" not in columns:
            return False
        target = "" if "Reverse" not in columns else """WHERE COALESCE("Reverse", '') <> '+'"""
        rows = self._conn.execute(
            sql_build(
                'SELECT DISTINCT $sequence, $modified, "Proteins" FROM evidence $target ORDER BY ALL',
                sequence=validate_identifier(sequence),
                modified=validate_identifier(modified),
                target=target,
            )
        ).fetchall()
        pepmap: dict[str, tuple[str, list[str]]] = {}
        for seq, mod, proteins in rows:
            peptidoform = to_proforma(str(mod), self._fixed)
            if proteins and peptidoform:
                pepmap.setdefault(peptidoform, (seq, list(dict.fromkeys(self._targets(self._protein_list(proteins))))))
        return self._write_pepmap(output_path, pepmap, "maxquant")

    def _intensity_columns(
        self,
        batch: pa.RecordBatch,
        channels: list[tuple[str, int]],
        ri_offset: int,
        runs: tuple[list, np.ndarray],
        types: dict[str, pa.DataType],
    ) -> dict[str, pa.Array]:
        """``intensities`` and ``additional_intensities``: per reporter channel, SILAC label, or of the LFQ intensity.

        Every evidence row is an identification, so a label without a quantity is
        kept with a null intensity; MaxQuant writes a missing quantity as 0. A label
        the SDRF does not assign in the row's run is left out; *runs* holds the SDRF
        labels of each distinct run and each row's run.
        """
        if channels:
            quantities = reporter_quantities(batch, channels, ri_offset, runs)
        elif self._multiplet:
            quantities = label_quantities(batch, self._multiplet, runs)
        else:
            quantities = lfq_quantities(batch, _FEATURE_MAP["intensity"][0])
        return intensity_columns(quantities, types)

    def _evidence_protein_fields(self, row: dict, pg_maps: dict | None) -> tuple:
        """Resolve protein membership, group confidence, and genes."""
        resolved = self._group_from_ids(row, pg_maps)
        group, unique, group_unique = resolved if resolved is not None else self._group_from_leading_proteins(row, pg_maps)
        group = group or {"accessions": [], "anchor": None, "qvalue": None, "genes": None}
        # Protein accessions (list of pg_protein structs)
        pg_accessions = [
            {"accession": acc, "start": None, "end": None, "pre": None, "post": None} for acc in group["accessions"]
        ] or None

        # Gene names
        gg_raw = row.get(self._resolved.get("gg_names", "Gene names"))
        gg_names = str(gg_raw).split(";") if pd.notna(gg_raw) and gg_raw else None
        if not gg_names:
            gg_names = group["genes"]
        return pg_accessions, group["anchor"], unique, group_unique, group["qvalue"], gg_names
