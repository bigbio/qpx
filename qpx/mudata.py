"""MuData export — assemble QPX dataset into a MuData object.

Each modality (precursors, proteins, expression, differential) becomes
an AnnData layer inside the MuData container.  Feature-to-protein
mapping is stored as a boolean sparse adjacency matrix in
``mdata.varp["feature_mapping"]``.
"""

from __future__ import annotations

import contextlib
import logging
import threading
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import TYPE_CHECKING

import duckdb
import numpy as np
from scipy import sparse

from qpx._version import __version__
from qpx.core.lazy_pandas import pd
from qpx.core.mudata_expression import _build_differential_adata, _build_expression_adata
from qpx.core.mudata_obs import UNIT_SEPARATOR, _has_view, _load_run_obs, _load_unit_obs
from qpx.core.query import _escape_sql_string
from qpx.core.sql import sql_build
from qpx.core.threads import command_cpus, map_on_threads
from qpx.version import QPX_SPEC_VERSION

if TYPE_CHECKING:
    from qpx.core.engine import DuckDBEngine
    from qpx.dataset import Dataset

logger = logging.getLogger(__name__)

_VALID_MODALITIES = {"precursors", "proteins", "expression", "differential"}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _codes(column) -> tuple[np.ndarray, list]:
    """The code of each row of an Arrow string column among its distinct values, -1 for a null, and those values.

    The chunks are encoded as they are, each on a thread, and their dictionaries
    unified, which keeps the values in the order of their first row, as one
    encoding of the column orders them. Combining the chunks first would copy the
    column, and its int32 string offsets overflow once it holds 2 GiB, as a TMT
    run_file_name column repeated per channel did (MSV000085836, bigbio/qpx#316).
    """
    import pyarrow as pa
    import pyarrow.compute as pc

    if pa.types.is_dictionary(column.type):
        # dictionary_encode returns a dictionary column as it is, with a dictionary per chunk.
        column = column.cast(column.type.value_type)
    if not column.num_chunks:
        return np.empty(0, dtype=np.int32), []
    encoded = pa.chunked_array(map_on_threads(pc.dictionary_encode, column.chunks)).unify_dictionaries()
    indices = pa.chunked_array([chunk.indices for chunk in encoded.chunks], pa.int32())
    return pc.fill_null(indices, -1).to_numpy(), encoded.chunk(0).dictionary.to_pylist()


def _dictionary_positions(column, index: pd.Index) -> np.ndarray:
    """Map an Arrow string column onto positions in *index*, -1 for a null or a value it lacks.

    ``pd.Index.get_indexer`` hashes every element, so on a long table it hashes
    one Python string per row. Through the column's codes the hashing runs once
    per *distinct* value — for a feature table with hundreds of millions of
    rows over tens of thousands of precursors that is a different order of
    magnitude of work, and it never materialises the row-wise Python strings.
    """
    codes, values = _codes(column)
    # The code -1 of a null reads the -1 appended.
    return np.append(index.get_indexer(values), -1)[codes]


def _axis(column, name: str) -> tuple[pd.Index, np.ndarray]:
    """The sorted distinct values of an Arrow string column, as an index named *name*, and each row's position in it."""
    codes, values = _codes(column)
    index = pd.Index(sorted(values), name=name)
    return index, np.append(index.get_indexer(values), -1)[codes]


def _pivot_positions(
    row_pos: np.ndarray, col_pos: np.ndarray, values: np.ndarray, shape: tuple[int, int], duplicates: str
) -> tuple[sparse.csr_matrix, int]:
    """Pivot *values* into the cells at their row and column positions and count the cells measured twice.

    A position of -1 is no cell. Several long rows can land in one matrix cell,
    e.g. a MaxQuant precursor quantified by an MS/MS and a match-between-runs
    feature in one run. They are combined with *duplicates* (``"sum"`` or
    ``"mean"``) and the number of such cells is returned, so the caller can
    report it instead of summing silently.
    """
    # A cell without a stored value is not measured, so a null quantity stores nothing
    mask = (row_pos >= 0) & (col_pos >= 0) & ~np.isnan(values)
    data = values[mask]
    positions = (row_pos[mask], col_pos[mask])

    # tocsr() sums duplicate coordinates; fewer stored cells than rows means some
    # cells got more than one value.
    matrix = sparse.coo_matrix((data, positions), shape=shape).tocsr()
    if matrix.nnz == len(data):
        return matrix, 0
    # Same coordinates, so the counts line up with matrix.data cell for cell.
    counts = sparse.coo_matrix((np.ones(len(data), dtype=np.float32), positions), shape=shape).tocsr()
    if duplicates == "mean":
        matrix.data /= counts.data
    return matrix, int(np.count_nonzero(counts.data > 1))


# pg is flattened since 1.1 (scalar ``label``), so its label queries read the
# column directly; feature keeps the intensities list<struct>.
_LABEL_QUERIES: dict[str, str] = {
    "feature": "SELECT i.label FROM (SELECT UNNEST(intensities) AS i FROM feature) LIMIT 1",
    "pg": "SELECT label FROM pg WHERE label IS NOT NULL LIMIT 1",
}

_MULTIPLEXED_QUERIES: dict[str, str] = {
    "feature": "SELECT COUNT(DISTINCT i.label) FROM (SELECT UNNEST(intensities) AS i FROM feature)",
    "pg": "SELECT COUNT(DISTINCT label) FROM pg WHERE label IS NOT NULL",
}


# Long rows of the precursors modality. Entries without a quantity are left out,
# so an absent cell is not quantified; several rows of one cell (the features of
# one precursor in one run and label) are combined as ``duplicates`` says.
# $label selects one label or every label, and $decoy_filter leaves decoys out
# unless they are asked for.
# UNNEST stays in the select list: a filter on a lateral CROSS JOIN UNNEST runs ~30x slower.
_PRECURSOR_QUERY = """
    SELECT run_file_name, CAST(i.label AS VARCHAR) AS intensity_label, precursor_id, i.intensity
    FROM (
        SELECT f.run_file_name,
               f.peptidoform || '|' || CAST(f.charge AS VARCHAR) AS precursor_id,
               UNNEST(f.intensities) AS i
        FROM feature f
        WHERE $decoy_filter
    )
    WHERE i.intensity IS NOT NULL AND $label
    """

# The additional intensities (normalized, LFQ, iBAQ) of each label of a feature, which
# become layers by name: those with a quantity, in their order.
_PRECURSOR_LAYER_QUERY = """
    SELECT run_file_name, CAST(a.label AS VARCHAR) AS intensity_label, precursor_id,
           list_filter(a.intensities, lambda x: x.intensity_value IS NOT NULL) AS intensities
    FROM (
        SELECT f.run_file_name,
               f.peptidoform || '|' || CAST(f.charge AS VARCHAR) AS precursor_id,
               UNNEST(f.additional_intensities) AS a
        FROM feature f
        WHERE $decoy_filter
    )
    WHERE $label
    """

_PRECURSOR_IMPUTED_QUERY = """
    SELECT run_file_name, intensity_label, precursor_id, 1.0::FLOAT AS intensity
    FROM (
        SELECT f.run_file_name,
               f.peptidoform || '|' || CAST(f.charge AS VARCHAR) AS precursor_id,
               UNNEST(f.imputed_labels) AS intensity_label
        FROM feature f
        WHERE $decoy_filter
    )
    WHERE $label
    """

# A protein group is quantified once per quantification unit -- the grouped_runs
# set of fractions aggregated together -- and label (docs/spec/data-model.md), so
# the unit is the observation, named by its distinct member runs (sorted, joined
# by UNIT_SEPARATOR; a single-run unit keeps its run_file_name). Exploding
# grouped_runs instead gave every fraction an observation holding a copy of the
# unit's value, which multiplied any sum over observations by the fraction count.
# Variables are groups keyed by their sorted membership, since two groups can be
# led by the same protein. The pg view is flattened: one row per label, scalar
# label and intensity. Rows without grouped_runs (empty or null) belong to no unit.
_UNIT_SQL = f"array_to_string(list_sort(list_distinct(p.grouped_runs)), '{UNIT_SEPARATOR}')"
_GROUP_SQL = "array_to_string(list_sort(list_distinct(p.pg_accessions)), ';')"
_PG_ROWS_SQL = "$decoy_filter AND len(p.grouped_runs) > 0 AND $label"

_PROTEIN_QUERY = f"""
    SELECT {_UNIT_SQL} AS grouped_runs,
           CAST(p.label AS VARCHAR) AS intensity_label,
           {_GROUP_SQL} AS protein_group,
           p.intensity
    FROM pg p
    WHERE p.intensity IS NOT NULL AND {_PG_ROWS_SQL}
    """

_PROTEIN_IMPUTED_QUERY = f"""
    SELECT {_UNIT_SQL} AS grouped_runs,
           CAST(p.label AS VARCHAR) AS intensity_label,
           {_GROUP_SQL} AS protein_group,
           1.0::FLOAT AS intensity
    FROM pg p
    WHERE p.is_imputed AND {_PG_ROWS_SQL}
    """

_PROTEIN_LAYER_QUERY = f"""
    SELECT grouped_runs, intensity_label, protein_group,
           list_filter(a.intensities, lambda x: x.intensity_value IS NOT NULL) AS intensities
    FROM (
        SELECT {_UNIT_SQL} AS grouped_runs,
               CAST(p.label AS VARCHAR) AS intensity_label,
               {_GROUP_SQL} AS protein_group,
               UNNEST(p.additional_intensities) AS a
        FROM pg p
        WHERE {_PG_ROWS_SQL}
    )
    WHERE a.label = intensity_label
    """

_PROTEIN_VAR_QUERY = sql_build(
    """
    SELECT $group AS protein_group,
           min(p.anchor_protein) AS anchor_protein,
           min(p.gg_names[1]) AS gene_name
    FROM pg p
    GROUP BY ALL
    """,
    group=_GROUP_SQL,
)

# Decoys are left out unless asked for: pg.md requires consumers to filter them,
# and a MuData matrix has no row-level flag a consumer could filter on.
_DECOY_FILTERS = {
    "feature": "f.is_decoy IS NOT TRUE",
    "pg": "p.is_decoy IS NOT TRUE",
}

_DECOY_VAR_QUERIES = {
    "feature": """
        SELECT f.peptidoform || '|' || CAST(f.charge AS VARCHAR) AS name, bool_or(f.is_decoy) AS is_decoy
        FROM feature f GROUP BY 1""",
    "pg": sql_build("SELECT $group AS name, bool_or(p.is_decoy) AS is_decoy FROM pg p GROUP BY 1", group=_GROUP_SQL),
}

_DUPLICATE_AGGREGATIONS = ("sum", "mean")


def _label_condition(column: str, intensity_label: str | None) -> str:
    """SQL predicate selecting *intensity_label* in *column*, or every label when it is None."""
    if intensity_label is None:
        return f"{column} IS NOT NULL"
    return f"{column} = '{_escape_sql_string(intensity_label)}'"


def _query_arrow(engine: DuckDBEngine, query: str, label_column: str, intensity_label: str | None, decoy_filter: str):
    """Run one of the modality queries for the selected labels as an Arrow table."""
    return _modality_relation(engine, query, label_column, intensity_label, decoy_filter).to_arrow_table()


# Rows of a layer query read at a time: of each batch only the positions and values are kept.
_LAYER_BATCH_ROWS = 1_000_000


def _query_batches(engine: DuckDBEngine, query: str, label_column: str, intensity_label: str | None, decoy_filter: str):
    """Run one of the modality queries for the selected labels as a reader of Arrow record batches."""
    return _modality_relation(engine, query, label_column, intensity_label, decoy_filter).to_arrow_reader(_LAYER_BATCH_ROWS)


def _modality_relation(engine: DuckDBEngine, query: str, label_column: str, intensity_label: str | None, decoy_filter: str):
    """One of the modality queries for the selected labels, as a relation."""
    sql = sql_build(query, label=_label_condition(label_column, intensity_label), decoy_filter=decoy_filter)
    return engine.connection.sql(sql)


def _decoy_filter(table: str, include_decoys: bool) -> str:
    """SQL predicate on *table*'s rows: every row, or targets only."""
    return "TRUE" if include_decoys else _DECOY_FILTERS[table]


def _detect_intensity_label(engine: DuckDBEngine, table: str = "feature") -> str | None:
    """Return the first intensity label of the given table, or None when it has none."""
    rows = engine.execute(_LABEL_QUERIES[table]).fetchall()
    return rows[0][0] if rows else None


def _pair_codes(table, key_col: str) -> tuple[np.ndarray, list[tuple[str, str]], list[str]]:
    """Each row's code among the *key_col* and label pairs of *table*, -1 for a null, with each code's pair and ``<key>|<label>`` id."""
    key_codes, keys = _codes(table.column(key_col))
    label_codes, labels = _codes(table.column("intensity_label"))
    codes = np.where((key_codes >= 0) & (label_codes >= 0), key_codes * len(labels) + label_codes, -1)
    pairs = [(key, label) for key in keys for label in labels]
    return codes, pairs, [f"{key}|{label}" for key, label in pairs]


def _observation_positions(table, intensity_label: str | None, key_col: str, observations: pd.Index) -> np.ndarray:
    """Each row's position in *observations*, -1 for none: of its *key_col*, or over every label of its ``<key>|<label>`` id."""
    if intensity_label is not None:
        return _dictionary_positions(table.column(key_col), observations)
    codes, _, ids = _pair_codes(table, key_col)
    return np.append(observations.get_indexer(ids), -1)[codes]


def _intensities(table) -> np.ndarray:
    """The ``intensity`` column as float32, NaN for a null."""
    return table.column("intensity").to_numpy(zero_copy_only=False).astype(np.float32)


def _cells(table, intensity_label: str | None, key_col: str, var_col: str, axes):
    """Each row's observation and variable position on *axes*, -1 for none, and its intensity."""
    observations, variables = axes
    return (
        _observation_positions(table, intensity_label, key_col, observations),
        _dictionary_positions(table.column(var_col), variables),
        _intensities(table),
    )


def _prepare_observations_arrow(
    table,
    intensity_label: str | None,
    key_col: str = "run_file_name",
):
    """Create the matrix rows: the observations, their *key_col* (run or unit) / label lookup keys and each row's position.

    Returns ``(obs_index, observation_keys, row_positions)``, -1 for a row of no
    observation. Over every label an observation is ``<key>|<label>``, made
    once per pair present rather than once per row: a long table would make
    hundreds of millions of throwaway strings.
    """
    if intensity_label is not None:
        obs_index, positions = _axis(table.column(key_col), key_col)
        keys = pd.DataFrame({key_col: obs_index, "intensity_label": str(intensity_label)}, index=obs_index)
        return obs_index, keys, positions
    codes, pairs, ids = _pair_codes(table, key_col)
    named = {}
    for code in np.flatnonzero(np.bincount(codes + 1, minlength=len(pairs) + 1)[1:]):
        # Pairs that one id names, through a "|" inside a key or label, keep the first.
        named.setdefault(ids[code], pairs[code])
    obs_index = pd.Index(sorted(named), name="observation_id")
    keys = pd.DataFrame([named[name] for name in obs_index], index=obs_index, columns=[key_col, "intensity_label"])
    return obs_index, keys, np.append(obs_index.get_indexer(ids), -1)[codes]


def _attach_uns_metadata(engine: DuckDBEngine, mdata) -> None:
    """Attach project metadata from dataset.parquet to MuData.uns."""
    try:
        df = engine.execute("SELECT * FROM dataset LIMIT 1").fetchdf()
    except duckdb.Error:
        logger.debug("No dataset table found; skipping dataset metadata.")
    else:
        if not df.empty:
            row = df.iloc[0]
            for col in df.columns:
                val = row[col]
                if val is None:
                    continue
                # pd.isna() catches np.nan, pd.NA, pd.NaT on scalars; guarded by is_scalar
                # so that dicts/lists/arrays do not raise or get misclassified.
                if pd.api.types.is_scalar(val) and pd.isna(val):
                    continue
                mdata.uns[col] = val

    mdata.uns["qpx_version"] = QPX_SPEC_VERSION
    mdata.uns["writer_version"] = __version__


# ---------------------------------------------------------------------------
# Modality builders
# ---------------------------------------------------------------------------


def _pivot_modality(name: str, cells, axes, duplicates: str):
    """Pivot a modality's intensities, its *cells* as :func:`_cells` gives them, and report cells that received several values."""
    matrix, n_cells = _pivot_positions(*cells, tuple(map(len, axes)), duplicates)
    if n_cells:
        logger.warning(
            "MuData %s: %d cells received more than one intensity (several features or groups for one "
            "observation); combined with %r. Pass duplicates= to choose.",
            name,
            n_cells,
            duplicates,
        )
    return matrix, {"aggregation": duplicates, "cells": n_cells}


def _decoy_flags(engine: DuckDBEngine, table: str, names: pd.Index) -> np.ndarray:
    """Return ``is_decoy`` for each var name (precursor id or anchor protein)."""
    flags = engine.execute(_DECOY_VAR_QUERIES[table]).fetchdf().set_index("name")["is_decoy"]
    return flags.reindex(names).fillna(False).astype(bool).to_numpy()


def _additional_layers(batches, intensity_label: str | None, key_col: str, var_col: str, axes, duplicates: str):
    """One layer per additional intensity name, on the observations and variables of X.

    The rows, each holding the ``intensities`` of one observation and variable,
    come in record *batches*. Every row is positioned once, only the positions,
    names and values of a batch's intensities are kept, and the intensities of
    each name are pivoted in their order.
    """
    import pyarrow as pa
    import pyarrow.compute as pc

    parts: list[tuple[np.ndarray, ...]] = []
    names: dict[str, int] = {}
    for batch in batches:
        table = pa.Table.from_batches([batch])
        intensities = table.column("intensities")
        # A row's position for each of its intensities.
        parents = pc.list_parent_indices(intensities).to_numpy()
        row_pos = _observation_positions(table, intensity_label, key_col, axes[0]).astype(np.int32)[parents]
        col_pos = _dictionary_positions(table.column(var_col), axes[1]).astype(np.int32)[parents]
        entries = pc.list_flatten(intensities)
        values = pc.struct_field(entries, "intensity_value").to_numpy(zero_copy_only=False).astype(np.float32)
        batch_codes, batch_names = _codes(pc.struct_field(entries, "intensity_name"))
        # The batch's codes among the names of every batch; the -1 of a null reads the -1 appended.
        codes = np.array([names.setdefault(name, len(names)) for name in batch_names] + [-1], dtype=np.int32)[batch_codes]
        parts.append((row_pos, col_pos, values, codes))
    if not parts:
        return {}
    row_pos, col_pos, values, codes = (np.concatenate(columns) for columns in zip(*parts))
    del parts
    shape = tuple(map(len, axes))

    def pivot(code: int) -> sparse.csr_matrix:
        rows = codes == code
        return _pivot_positions(row_pos[rows], col_pos[rows], values[rows], shape, duplicates)[0]

    ordered = sorted(names.items())
    return dict(zip((name for name, _ in ordered), map_on_threads(pivot, [code for _, code in ordered])))


def _imputed_mask_layer(table, intensity_label: str | None, key_col: str, var_col: str, axes):
    """The ``imputed_mask`` layer, 1 in the cells the tool imputed; empty when none are."""
    if table.num_rows == 0:
        return {}
    # Summed cells stack the flags of the rows behind them.
    matrix, _ = _pivot_positions(*_cells(table, intensity_label, key_col, var_col, axes), tuple(map(len, axes)), "sum")
    return {"imputed_mask": matrix.sign()}


def _build_precursor_adata(
    engine: DuckDBEngine,
    intensity_label: str | None,
    include_decoys: bool = False,
    duplicates: str = "sum",
):
    """Build AnnData from feature.parquet.

    obs = runs (one label) or run/label pairs (all labels),
    var = peptidoform|charge (with is_decoy when decoys are included),
    X = sparse intensity matrix, layers = the additional intensities by name.
    """
    import anndata as ad

    decoys = _decoy_filter("feature", include_decoys)
    table = _query_arrow(engine, _PRECURSOR_QUERY, "i.label", intensity_label, decoys)
    if table.num_rows == 0:
        return ad.AnnData()

    observations, observation_keys, row_pos = _prepare_observations_arrow(table, intensity_label)
    precursors, col_pos = _axis(table.column("precursor_id"), "precursor_id")
    axes = (observations, precursors)

    intensity_matrix, duplicate_info = _pivot_modality("precursors", (row_pos, col_pos, _intensities(table)), axes, duplicates)
    # The rows are pivoted: free them before the layer rows are fetched.
    del table, row_pos, col_pos
    layer_rows = _query_batches(engine, _PRECURSOR_LAYER_QUERY, "a.label", intensity_label, decoys)
    layers = _additional_layers(layer_rows, intensity_label, "run_file_name", "precursor_id", axes, duplicates)
    if "imputed_labels" in engine.view_columns("feature"):
        imputed = _query_arrow(engine, _PRECURSOR_IMPUTED_QUERY, "intensity_label", intensity_label, decoys)
        layers |= _imputed_mask_layer(imputed, intensity_label, "run_file_name", "precursor_id", axes)

    obs = _load_run_obs(engine, observation_keys, all_labels=intensity_label is None)
    var = pd.DataFrame(index=precursors)
    if include_decoys:
        var["is_decoy"] = _decoy_flags(engine, "feature", precursors)

    return ad.AnnData(X=intensity_matrix, obs=obs, var=var, layers=layers, uns={"qpx_duplicates": duplicate_info})


def _build_protein_adata(
    engine: DuckDBEngine,
    intensity_label: str | None,
    include_decoys: bool = False,
    duplicates: str = "sum",
):
    """Build AnnData from pg.parquet.

    obs = quantification units (one label) or unit/label pairs (all labels);
    var = protein groups (sorted distinct ``pg_accessions`` joined by ``;``) with
    ``anchor_protein`` and ``gene_name`` (and ``is_decoy`` when decoys are
    included); X = sparse intensity matrix; layers = the additional intensities
    by name.
    """
    import anndata as ad

    decoys = _decoy_filter("pg", include_decoys)
    table = _query_arrow(engine, _PROTEIN_QUERY, "p.label", intensity_label, decoys)
    if table.num_rows == 0:
        return ad.AnnData()

    observations, observation_keys, row_pos = _prepare_observations_arrow(table, intensity_label, key_col="grouped_runs")
    groups, col_pos = _axis(table.column("protein_group"), "protein_group")
    axes = (observations, groups)

    intensity_matrix, duplicate_info = _pivot_modality("proteins", (row_pos, col_pos, _intensities(table)), axes, duplicates)
    # The rows are pivoted: free them before the layer rows are fetched.
    del table, row_pos, col_pos
    layer_rows = _query_batches(engine, _PROTEIN_LAYER_QUERY, "p.label", intensity_label, decoys)
    layers = _additional_layers(layer_rows, intensity_label, "grouped_runs", "protein_group", axes, duplicates)
    if "is_imputed" in engine.view_columns("pg"):
        imputed = _query_arrow(engine, _PROTEIN_IMPUTED_QUERY, "p.label", intensity_label, decoys)
        layers |= _imputed_mask_layer(imputed, intensity_label, "grouped_runs", "protein_group", axes)

    obs = _load_unit_obs(engine, observation_keys, all_labels=intensity_label is None)

    # A missing gene must still serialise as a string. When every protein lacks a
    # gene the column comes back float64 (all NaN) and h5py refuses to write var
    # ("Can't implicitly convert non-string objects to strings"). That is the norm
    # for TMT datasets whose consensusXML carries no GN= descriptions, so gg_names
    # is NULL on every row. Same reason _load_run_obs fills its string columns.
    var = engine.execute(_PROTEIN_VAR_QUERY).fetchdf().set_index("protein_group").reindex(groups)
    var = var.fillna("").astype(str)
    if include_decoys:
        var["is_decoy"] = _decoy_flags(engine, "pg", groups)

    return ad.AnnData(X=intensity_matrix, obs=obs, var=var, layers=layers, uns={"qpx_duplicates": duplicate_info})


def _build_feature_mapping(engine: DuckDBEngine, mdata) -> sparse.csr_matrix:
    """Build boolean sparse adjacency linking precursor IDs to protein groups.

    Returns a symmetric CSR matrix of shape (N, N) where N is ``mdata.n_vars``
    — the total number of var_names across **all** modalities present, in their
    global-axis order — so the matrix is assignable to ``mdata.varp`` even when
    expression / differential modalities are also built (bigbio/qpx#252). The
    precursor and protein blocks are positioned by their per-modality offset on
    the global var axis (not by a global name lookup), so a protein accession
    that also appears as an expression var is never mislocated. Non-zero entries
    indicate that a feature of the precursor belongs to the group
    (``feature.pg_accessions``).
    """
    if "precursors" not in mdata.mod or "proteins" not in mdata.mod:
        raise ValueError("Both 'precursors' and 'proteins' modalities are required for feature mapping.")

    # Per-modality offsets on the global var axis (modalities are concatenated in
    # mdata.mod insertion order). Sizing/positioning against the full axis is what
    # keeps the mapping valid — and present — with a 3rd/4th modality around.
    offsets: dict[str, int] = {}
    running = 0
    for name, adata in mdata.mod.items():
        offsets[name] = running
        running += adata.n_vars
    n = running  # == mdata.n_vars

    precursor_names = pd.Index(mdata.mod["precursors"].var_names)
    protein_names = pd.Index(mdata.mod["proteins"].var_names)

    # Query mapping from feature table
    sql = """
    SELECT DISTINCT
           f.peptidoform || '|' || CAST(f.charge AS VARCHAR) AS precursor_id,
           array_to_string(list_sort(list_distinct(list_transform(f.pg_accessions, lambda x: x.accession))), ';')
               AS protein_group
    FROM feature f
    """
    df = engine.execute(sql).fetchdf()

    if df.empty:
        return sparse.csr_matrix((n, n), dtype=bool)

    precursor_local = precursor_names.get_indexer(df["precursor_id"])
    protein_local = protein_names.get_indexer(df["protein_group"])

    mask = (precursor_local >= 0) & (protein_local >= 0)
    precursor_pos = precursor_local[mask] + offsets["precursors"]
    protein_pos = protein_local[mask] + offsets["proteins"]

    data = np.ones(len(precursor_pos) * 2, dtype=bool)
    rows = np.concatenate([precursor_pos, protein_pos])
    cols = np.concatenate([protein_pos, precursor_pos])

    mat = sparse.coo_matrix((data, (rows, cols)), shape=(n, n))
    return mat.tocsr()


# ---------------------------------------------------------------------------
# Top-level assembler
# ---------------------------------------------------------------------------


def _available_quant_modalities(dataset: Dataset) -> set[str]:
    """Return quantification modalities with registered QPX source structures."""
    sources = {"precursors": dataset.feature, "proteins": dataset.pg}
    return {name for name, structure in sources.items() if structure is not None}


def _try_build_modality(name: str, builder, mod: dict, failures: dict[str, str] | None = None) -> None:
    """Call *builder*, add the result to *mod* if non-empty.

    A modality that raises is logged and skipped so one bad view cannot cost the
    caller every other modality. The reason is also recorded in *failures*: a
    warning in a log is not something a caller can branch on, and a MuData that
    is quietly missing a modality is indistinguishable from one that never had
    it. MSV000085836 shipped an h5mu with proteins and no precursors that way
    (bigbio/qpx#316).
    """
    try:
        adata = builder()
        if adata is not None and (not hasattr(adata, "n_obs") or adata.n_obs > 0):
            mod[name] = adata
    except Exception as exc:
        logger.warning("Failed to build %s modality: %s", name, exc)
        if failures is not None:
            failures[name] = f"{type(exc).__name__}: {exc}"


def _is_multiplexed(engine: DuckDBEngine, table: str) -> bool:
    """Return True when *table* carries more than one distinct intensity label.

    Multiplexed data (isobaric TMT/iTRAQ, plexDIA) has many channel labels per
    run; label-free has a single label ("LFQ"). Detection drives whether obs is
    expanded over run x channel or kept at the run level.
    """
    return engine.execute(_MULTIPLEXED_QUERIES[table]).fetchall()[0][0] > 1


def _select_intensity_labels(
    engine: DuckDBEngine,
    intensity_label: str | None,
    all_intensity_labels: bool,
) -> tuple[str | None, str | None]:
    """Select feature/PG labels while preserving their table-specific defaults.

    ``None`` means "expand over every channel" (run x label observations); a
    concrete label means the single-label, run-level contract. Multiplexed
    tables auto-expand so isobaric/plexDIA data never collapses to one channel.
    """
    if all_intensity_labels:
        if intensity_label is not None:
            raise ValueError("intensity_label cannot be combined with all_intensity_labels=True")
        return None, None

    if intensity_label is not None:
        return intensity_label, intensity_label

    # Without a feature label (e.g. a proteins-only build) the precursors expand
    # over every label rather than aborting the whole MuData assembly.
    feature_label = None
    if _has_view(engine, "feature") and not _is_multiplexed(engine, "feature"):
        feature_label = _detect_intensity_label(engine, "feature")
    protein_label = feature_label
    if _has_view(engine, "pg"):
        if _is_multiplexed(engine, "pg"):
            protein_label = None
        else:
            detected = _detect_intensity_label(engine, "pg")
            protein_label = feature_label if detected is None else detected
    return feature_label, protein_label


def _requested_modalities(dataset: Dataset, modalities: list[str] | None) -> set[str]:
    """Validate *modalities*, defaulting to every available one."""
    if modalities is None:
        return _available_quant_modalities(dataset) | {"expression", "differential"}
    unknown = set(modalities) - _VALID_MODALITIES
    if unknown:
        raise ValueError(f"Unknown modalities: {unknown}. Valid: {sorted(_VALID_MODALITIES)}")
    return set(modalities)


def _fill_string_nans(mdata) -> None:
    """Replace NaN in object columns, which h5py cannot write in vlen-string arrays."""
    for adata in mdata.mod.values():
        for frame in (adata.obs, adata.var):
            str_cols = frame.select_dtypes(include=["object"]).columns
            if len(str_cols):
                frame[str_cols] = frame[str_cols].fillna("")


def build_mudata(
    dataset: Dataset,
    intensity_label: str | None = None,
    modalities: list[str] | None = None,
    all_intensity_labels: bool = False,
    include_decoys: bool = False,
    duplicates: str = "sum",
):
    """Assemble QPX dataset into a MuData object.

    Parameters
    ----------
    dataset : Dataset
        An open QPX Dataset instance.
    intensity_label : str, optional
        Intensity label to extract (e.g. "TMT126").  When omitted, label-free
        data auto-detects its single label, while multiplexed (isobaric/plexDIA)
        data expands over every channel as ``run|label`` (precursors) and
        ``grouped_runs|label`` (proteins) observations.
    modalities : list of str, optional
        Which modalities to include.  Valid values:
        ``"precursors"``, ``"proteins"``, ``"expression"``, ``"differential"``.
        Defaults to all available.
    all_intensity_labels : bool
        Force every intensity label into a separate ``run|label`` (precursors)
        or ``grouped_runs|label`` (proteins) observation; obs then carries the
        ``run_file_name`` or ``grouped_runs`` and ``intensity_label`` columns.
        Defaults to False: label-free data then keeps one observation per run
        (per unit for proteins), while multiplexed data still auto-expands over
        its channels (so isobaric/plexDIA never collapses to a single channel).
    include_decoys : bool
        Keep decoy precursors and protein groups, flagged in ``var["is_decoy"]``.
        Defaults to False: decoys are left out of both matrices.
    duplicates : {"sum", "mean"}
        How to combine several intensities that land in one cell, such as two
        features of one precursor in one run. The count of such cells is
        stored in each modality's ``uns["qpx_duplicates"]`` and logged.

    Returns
    -------
    mudata.MuData
        ``proteins`` observations are quantification units (one ``grouped_runs``
        set, per label when expanded), named by their member runs joined by
        ``;``; a single-run unit keeps its run name.
    """
    import mudata as mu

    if duplicates not in _DUPLICATE_AGGREGATIONS:
        raise ValueError(f"duplicates must be one of {_DUPLICATE_AGGREGATIONS}, got {duplicates!r}")
    engine = dataset._engine
    ds_path = Path(dataset.path)
    file_prefix = dataset.file_prefix
    requested = _requested_modalities(dataset, modalities)
    feat_intensity, pg_intensity = _select_intensity_labels(engine, intensity_label, all_intensity_labels)

    mod: dict = {}
    builders = {
        "precursors": lambda: _build_precursor_adata(engine, feat_intensity, include_decoys, duplicates),
        "proteins": lambda: _build_protein_adata(engine, pg_intensity, include_decoys, duplicates),
        "expression": lambda: _build_expression_adata(ds_path, file_prefix),
        "differential": lambda: _build_differential_adata(ds_path, file_prefix),
    }
    failures: dict[str, str] = {}
    for name, builder in builders.items():
        if name in requested:
            _try_build_modality(name, builder, mod, failures)

    mdata = mu.MuData(mod)
    # mudata 0.4 no longer copies the modalities' obs and var columns to the global axes on construction.
    mdata.pull_obs()
    mdata.pull_var()

    # Surface build failures on the object itself, so a caller can detect an
    # incomplete view without scraping the log. Always set the key, so its
    # absence means "built by an older qpx", not "nothing failed".
    mdata.uns["qpx_failed_modalities"] = dict(failures)
    mdata.uns["qpx_include_decoys"] = bool(include_decoys)

    # Attach feature mapping if both precursors and proteins are present
    if "precursors" in mod and "proteins" in mod:
        try:
            mapping = _build_feature_mapping(engine, mdata)
            mdata.varp["feature_mapping"] = mapping
        except Exception as exc:
            logger.warning("Failed to build feature mapping: %s", exc)

    # Attach dataset-level metadata
    _attach_uns_metadata(engine, mdata)
    _fill_string_nans(mdata)
    return mdata


# Datasets below this size are deflated by HDF5, as a few chunks take less than the hand-off.
_THREADED_DEFLATE_MIN_BYTES = 1 << 20
# h5py.Group.create_dataset is replaced for one writer at a time.
_THREADED_DEFLATE_LOCK = threading.Lock()


def _deflated_on_threads(data, shape, dtype, kwds: dict) -> bool:
    """Whether :func:`_deflate_on_threads` deflates the dataset h5py creates of *data* with these arguments."""
    return (
        isinstance(data, np.ndarray)
        and data.ndim == 1
        and data.dtype.kind in "iuf"
        and data.nbytes >= _THREADED_DEFLATE_MIN_BYTES
        and (dtype is None or np.dtype(dtype) == data.dtype)
        and (shape is None or tuple(shape) == data.shape)
        and kwds.get("compression") == "gzip"
        and not set(kwds) - {"compression", "compression_opts", "maxshape", "chunks"}
    )


@contextlib.contextmanager
def _deflate_on_threads(threads: int):
    """Have the large one-dimensional numeric gzip datasets this thread creates deflated on *threads* threads.

    HDF5 deflates the chunks of a dataset one after another on the writing thread,
    most of the time an h5mu write takes. Here zlib deflates them at the dataset's
    level, as HDF5's filter does (the last chunk padded with zeros, as HDF5 pads it),
    on a pool, and they are written in order with ``write_direct_chunk``: the file is
    byte for byte the one HDF5 writes. Other datasets, and other threads, keep h5py's
    own path.
    """
    import h5py

    create_dataset = h5py.Group.create_dataset
    owner = threading.get_ident()

    def threaded(group, name, shape=None, dtype=None, data=None, **kwds):
        if threading.get_ident() != owner or not _deflated_on_threads(data, shape, dtype, kwds):
            return create_dataset(group, name, shape, dtype, data, **kwds)
        values = np.ascontiguousarray(data)
        dataset = create_dataset(group, name, shape=values.shape, dtype=values.dtype, **kwds)
        (rows,) = dataset.chunks
        level, size, raw = dataset.compression_opts, rows * values.itemsize, memoryview(values).cast("B")

        def deflate(start: int) -> bytes:
            chunk = raw[start : start + size]
            return zlib.compress(chunk if len(chunk) == size else bytes(chunk) + bytes(size - len(chunk)), level)

        for index, chunk in enumerate(pool.map(deflate, range(0, len(raw), size))):
            dataset.id.write_direct_chunk((index * rows,), chunk)
        return dataset

    with _THREADED_DEFLATE_LOCK, ThreadPoolExecutor(max_workers=threads, thread_name_prefix="qpx-deflate") as pool:
        h5py.Group.create_dataset = threaded
        try:
            yield
        finally:
            h5py.Group.create_dataset = create_dataset


def write_dataset_mudata(
    output_folder: Path | str,
    prefix: str,
    *,
    all_intensity_labels: bool = True,
) -> Path | None:
    """Assemble and write the MuData (.h5mu) view of a QPX dataset on disk.

    Shared by the converters (which refresh the view right after writing the
    parquet) and by ``qpxc transform`` commands that rewrite those parquet, so a
    stale h5mu never outlives the data it describes.

    Best-effort: expected dependency, database, validation, and I/O failures are
    logged and skipped rather than raised, because the parquet views — not the
    h5mu — are the dataset's source of truth. Running out of memory is raised.
    """
    output_folder = Path(output_folder)
    h5mu_path = output_folder / f"{prefix}.h5mu"
    h5mu_tmp = h5mu_path.with_name(f"{h5mu_path.stem}.tmp{h5mu_path.suffix}")
    try:
        # Core parquet files have already been refreshed, so an older MuData
        # view would be stale if this build fails.
        h5mu_path.unlink(missing_ok=True)

        from qpx.dataset import Dataset

        dataset = Dataset(str(output_folder), file_prefix=prefix)
        try:
            required_modalities = _available_quant_modalities(dataset)
            if not required_modalities:
                logger.info("Skipping muData for %s: no feature or pg quantification data", prefix)
                return None

            modalities = required_modalities | {"expression", "differential"}
            mdata = build_mudata(
                dataset,
                modalities=sorted(modalities),
                all_intensity_labels=all_intensity_labels,
            )
            missing = required_modalities - set(mdata.mod)
            if missing:
                # Say why, not just what: the build failure is the actionable part.
                reasons = getattr(mdata, "uns", None) or {}
                reasons = reasons.get("qpx_failed_modalities") or {}
                detail = "; ".join(f"{name} ({reasons[name]})" if name in reasons else name for name in sorted(missing))
                raise ValueError(f"Missing required quantification modalities: {detail}")
            # gzip took MSV000085836 from 587 to 404 MB and reads back identical; the shuffle
            # filter cannot be passed, because anndata applies it to scalar datasets in uns.
            with _deflate_on_threads(command_cpus()):
                mdata.write(str(h5mu_tmp), compression="gzip", compression_opts=4)
            h5mu_tmp.replace(h5mu_path)
        finally:
            dataset.close()
    except duckdb.OutOfMemoryException:
        # Running out of memory stops the command, as it does anywhere under --max-memory.
        raise
    except (ImportError, OSError, RuntimeError, TypeError, ValueError, duckdb.Error) as exc:
        logger.warning("Could not build muData for %s: %s", prefix, exc)
        return None
    finally:
        try:
            h5mu_tmp.unlink(missing_ok=True)
        except OSError as exc:
            logger.warning("Could not remove temporary muData file %s: %s", h5mu_tmp, exc)
    logger.info("Wrote muData to %s", h5mu_path)
    return h5mu_path
