"""Regression tests for qpx.mudata._attach_uns_metadata.

Previously _attach_uns_metadata only filtered None and float NaN; it missed
pd.NA (from pandas nullable dtypes when reading parquet). That caused
mdata.write() to fail on real data with:
    IORegistryError: No method registered for writing <class 'pandas._libs.missing.NAType'>

These tests ensure all scalar NA flavors are skipped while normal values
(including non-scalar dicts/lists) are preserved.
"""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import duckdb
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from scipy import sparse

mudata = pytest.importorskip("mudata")
anndata = pytest.importorskip("anndata")

from qpx.converters.orchestrator import BaseOrchestrator  # noqa: E402
from qpx.dataset import Dataset  # noqa: E402
from qpx.mudata import (  # noqa: E402
    _LABEL_QUERIES,
    _attach_uns_metadata,
    _codes,
    _detect_intensity_label,
    _dictionary_positions,
    _pivot_positions,
    build_mudata,
)
from qpx.version import QPX_SPEC_VERSION  # noqa: E402
from qpx.writers import FeatureWriter, PgWriter, RunWriter  # noqa: E402
from tests.conftest import make_feature_record, make_pg_record, make_run_record  # noqa: E402


def _pivot_to_sparse(
    df: pd.DataFrame,
    row_col: str,
    col_col: str,
    value_col: str,
    row_index: pd.Index,
    col_index: pd.Index,
) -> sparse.csr_matrix:
    """Pivot a long-form DataFrame into a sparse CSR matrix.

    Parameters
    ----------
    df : DataFrame
        Long-form data with at least *row_col*, *col_col*, *value_col*.
    row_col, col_col, value_col : str
        Column names for rows, columns, and values.
    row_index, col_index : pd.Index
        Pre-built indices that define the matrix shape.

    Returns
    -------
    scipy.sparse.csr_matrix
    """
    row_pos = row_index.get_indexer(df[row_col])
    col_pos = col_index.get_indexer(df[col_col])

    # Drop entries that did not match (-1)
    mask = (row_pos >= 0) & (col_pos >= 0)
    data = df[value_col].values[mask].astype(np.float32)
    row_pos = row_pos[mask]
    col_pos = col_pos[mask]

    mat = sparse.coo_matrix(
        (data, (row_pos, col_pos)),
        shape=(len(row_index), len(col_index)),
    )
    return mat.tocsr()


class _FakeResult:
    def __init__(self, df: pd.DataFrame) -> None:
        self._df = df

    def fetchdf(self) -> pd.DataFrame:
        return self._df


class _FakeEngine:
    """Minimal stand-in for qpx.core.engine.DuckDBEngine used by _attach_uns_metadata.

    _attach_uns_metadata only calls engine.execute(sql).fetchdf(), so this shim
    is sufficient and avoids spinning up a real DuckDB + parquet fixture.
    """

    def __init__(self, df: pd.DataFrame) -> None:
        self._df = df

    def execute(self, sql: str) -> _FakeResult:  # noqa: ARG002
        return _FakeResult(self._df)


class _FakeRowResult:
    """Returns a single-row fetchall() result."""

    def __init__(self, value) -> None:
        self._value = value

    def fetchall(self):
        """Return the value as one row, or no rows when it is None."""
        return [(self._value,)] if self._value is not None else []

    def fetchdf(self) -> pd.DataFrame:
        return pd.DataFrame()


class _TableAwareEngine:
    """Fake engine that dispatches based on SQL table references."""

    def __init__(self, table_labels: dict[str, str]) -> None:
        self._table_labels = table_labels

    def execute(self, sql: str, params=None) -> _FakeRowResult:  # noqa: ARG002
        for table, label in self._table_labels.items():
            if table in sql:
                return _FakeRowResult(label)
        return _FakeRowResult(None)


def _make_empty_mdata() -> "mudata.MuData":
    return mudata.MuData({"precursors": anndata.AnnData(X=np.zeros((1, 1)))})


def _patch_export_dataset(monkeypatch, *, feature, pg):
    """Install a minimal Dataset double and return its close tracker."""
    closed = []
    dataset = SimpleNamespace(
        psm=object(),
        feature=feature,
        pg=pg,
        close=lambda: closed.append(True),
    )
    monkeypatch.setattr("qpx.dataset.Dataset", lambda *_args, **_kwargs: dataset)
    return closed


def _write_mudata(tmp_path, prefix):
    """Invoke the automatic MuData export under test."""
    return BaseOrchestrator()._write_mudata(tmp_path, prefix)


def test_attach_uns_metadata_skips_all_na_flavors():
    """All scalar NA types must be filtered out of mdata.uns.

    Regression for IORegistryError on pd.NA when writing .h5mu.
    """
    df = pd.DataFrame(
        {
            "software_name": ["qpx"],
            "software_version": ["0.1.0"],
            "file_checksums": pd.array([pd.NA], dtype="object"),
            "file_row_counts": [None],
            "file_sizes_bytes": [np.nan],
            "creation_date": [pd.NaT],
            "total_structures": [5],
        }
    )
    mdata = _make_empty_mdata()

    _attach_uns_metadata(_FakeEngine(df), mdata)

    assert "file_checksums" not in mdata.uns
    assert "file_row_counts" not in mdata.uns
    assert "file_sizes_bytes" not in mdata.uns
    assert "creation_date" not in mdata.uns

    assert mdata.uns["software_name"] == "qpx"
    assert mdata.uns["software_version"] == "0.1.0"
    assert mdata.uns["total_structures"] == 5


def test_attach_uns_metadata_preserves_non_scalar_values():
    """Dicts and lists must not be misclassified as NA by pd.isna()."""
    df = pd.DataFrame(
        {
            "tags": [["a", "b"]],
            "config": [{"key": "value"}],
        }
    )
    mdata = _make_empty_mdata()

    _attach_uns_metadata(_FakeEngine(df), mdata)

    assert mdata.uns["tags"] == ["a", "b"]
    assert mdata.uns["config"] == {"key": "value"}


def test_attach_uns_metadata_always_stamps_qpx_versions():
    """Version identity is present even when dataset.parquet has no row."""
    mdata = _make_empty_mdata()

    _attach_uns_metadata(_FakeEngine(pd.DataFrame()), mdata)

    assert mdata.uns["qpx_version"] == QPX_SPEC_VERSION
    assert isinstance(mdata.uns["writer_version"], str)
    assert mdata.uns["writer_version"]


def test_attach_uns_metadata_allows_hdf5_write(tmp_path):
    """End-to-end: mdata.write() must succeed when dataset row contains pd.NA.

    This is the symptom we originally observed on real DIA-NN conversion output.
    """
    df = pd.DataFrame(
        {
            "software_name": ["qpx"],
            "file_checksums": pd.array([pd.NA], dtype="object"),
        }
    )
    mdata = _make_empty_mdata()
    _attach_uns_metadata(_FakeEngine(df), mdata)

    out = tmp_path / "roundtrip.h5mu"
    mdata.write(out)
    assert out.exists()
    assert out.stat().st_size > 0


def test_label_field_query_generates_table_specific_sql():
    """_LABEL_QUERIES must embed the table name, not hardcode 'feature'."""
    sql_feat = _LABEL_QUERIES["feature"]
    sql_pg = _LABEL_QUERIES["pg"]
    assert "feature" in sql_feat and "pg" not in sql_feat
    assert "pg" in sql_pg and "feature" not in sql_pg


def test_detect_intensity_label_per_table():
    """DIA-NN feature uses 'raw', pg uses 'LFQ' — each must be detected independently.

    Regression: previously _detect_intensity_label only inspected the feature table,
    causing _build_protein_adata to query pg WHERE label='raw' and get zero rows.
    """
    engine = _TableAwareEngine({"feature": "raw", "pg": "LFQ"})
    assert _detect_intensity_label(engine, "feature") == "raw"
    assert _detect_intensity_label(engine, "pg") == "LFQ"


def _write_quant_bundle(tmp_path, prefix, feature_intensities, protein_intensities):
    with FeatureWriter(tmp_path / f"{prefix}.feature.parquet") as writer:
        writer.write_batch([make_feature_record(intensities=feature_intensities)])
    with PgWriter(tmp_path / f"{prefix}.pg.parquet") as writer:
        # The group of the feature's default pg_accessions, so the two link.
        writer.write_batch([make_pg_record(intensities=protein_intensities, pg_accessions=["P12345"])])

    run = make_run_record()
    run["samples"] = [
        {
            "sample_accession": f"{prefix}_{entry['label']}",
            "label": entry["label"],
            "biological_replicate": index,
            "technical_replicate": 1,
        }
        for index, entry in enumerate(feature_intensities, start=1)
    ]
    with RunWriter(tmp_path / f"{prefix}.run.parquet") as writer:
        writer.write_batch([run])


def test_orchestrator_mudata_exports_all_channels_from_requested_prefix(tmp_path):
    """Automatic MuData export must include every channel and never mix prefixes."""
    _write_quant_bundle(
        tmp_path,
        "a",
        [{"label": "TMT126", "intensity": 900.0}],
        [{"label": "TMT126", "intensity": 9000.0}],
    )
    _write_quant_bundle(
        tmp_path,
        "z",
        [
            {"label": "TMT126", "intensity": 100.0},
            {"label": "TMT127N", "intensity": 200.0},
        ],
        [
            {"label": "TMT126", "intensity": 1000.0},
            {"label": "TMT127N", "intensity": 2000.0},
        ],
    )

    output = _write_mudata(tmp_path, "z")
    assert output == tmp_path / "z.h5mu"

    mdata = mudata.read_h5mu(output)
    precursor = mdata.mod["precursors"]
    protein = mdata.mod["proteins"]
    assert mdata.uns["qpx_version"] == QPX_SPEC_VERSION
    assert mdata.uns["writer_version"]
    assert list(precursor.obs_names) == ["run_01|TMT126", "run_01|TMT127N"]
    assert list(precursor.obs["sample_accession"]) == ["z_TMT126", "z_TMT127N"]
    np.testing.assert_allclose(precursor.X.toarray()[:, 0], [100.0, 200.0])
    np.testing.assert_allclose(protein.X.toarray()[:, 0], [1000.0, 2000.0])
    assert not (tmp_path / "z.tmp.h5mu").exists()


def test_orchestrator_mudata_expected_failure_is_best_effort(tmp_path, monkeypatch):
    """Expected assembly failures must not fail the primary conversion."""
    closed = _patch_export_dataset(monkeypatch, feature=object(), pg=None)

    def fail_build(dataset, modalities=None, all_intensity_labels=False):
        _ = dataset, modalities, all_intensity_labels
        raise ValueError("invalid MuData input")

    monkeypatch.setattr("qpx.mudata.build_mudata", fail_build)

    output = _write_mudata(tmp_path, "broken")

    assert output is None
    assert closed == [True]


def test_orchestrator_mudata_out_of_memory_stops_the_command(tmp_path, monkeypatch):
    """DuckDB running out of memory is raised, so --max-memory reports it instead of a run that lacks its .h5mu."""
    closed = _patch_export_dataset(monkeypatch, feature=object(), pg=None)

    def out_of_memory(*_args, **_kwargs):
        raise duckdb.OutOfMemoryException("Out of Memory Error: could not allocate block")

    monkeypatch.setattr("qpx.mudata.build_mudata", out_of_memory)

    with pytest.raises(duckdb.OutOfMemoryException):
        _write_mudata(tmp_path, "oom")
    assert not (tmp_path / "oom.tmp.h5mu").exists()
    assert closed == [True]


def test_orchestrator_mudata_write_failure_leaves_no_artifact(tmp_path, monkeypatch):
    """An interrupted HDF5 write must leave neither a final nor temporary file."""
    closed = _patch_export_dataset(monkeypatch, feature=object(), pg=None)

    def partial_write(path):
        """Write a partial file before simulating an HDF5 failure."""
        Path(path).write_bytes(b"partial")
        raise OSError("simulated write failure")

    partial_mdata = SimpleNamespace(
        mod={"precursors": object()},
        write=partial_write,
    )
    monkeypatch.setattr("qpx.mudata.build_mudata", lambda *_args, **_kwargs: partial_mdata)
    (tmp_path / "broken.h5mu").write_bytes(b"stale")

    output = _write_mudata(tmp_path, "broken")

    assert output is None
    assert not (tmp_path / "broken.h5mu").exists()
    assert not (tmp_path / "broken.tmp.h5mu").exists()
    assert closed == [True]


def test_orchestrator_mudata_skips_psm_only_dataset(tmp_path, monkeypatch):
    """Automatic export must not create an empty MuData for PSM-only output."""
    closed = _patch_export_dataset(monkeypatch, feature=None, pg=None)

    def fail_if_called(*_args, **_kwargs):
        pytest.fail("build_mudata must not run without feature or pg input")

    monkeypatch.setattr("qpx.mudata.build_mudata", fail_if_called)

    output = _write_mudata(tmp_path, "psm-only")

    assert output is None
    assert not (tmp_path / "psm-only.h5mu").exists()
    assert closed == [True]


def test_orchestrator_mudata_rejects_missing_required_modality(tmp_path, monkeypatch):
    """A failed core modality must not produce a partial MuData artifact."""
    closed = _patch_export_dataset(monkeypatch, feature=object(), pg=object())

    incomplete_mdata = SimpleNamespace(mod={"proteins": object()})
    monkeypatch.setattr("qpx.mudata.build_mudata", lambda *_args, **_kwargs: incomplete_mdata)

    output = _write_mudata(tmp_path, "incomplete")

    assert output is None
    assert not (tmp_path / "incomplete.h5mu").exists()
    assert not (tmp_path / "incomplete.tmp.h5mu").exists()
    assert closed == [True]


def test_build_mudata_explicit_label_keeps_run_level_contract(tmp_path):
    """Explicit single-label export keeps run observations and matches sample metadata."""
    _write_quant_bundle(
        tmp_path,
        "z",
        [
            {"label": "TMT126", "intensity": 100.0},
            {"label": "TMT127N", "intensity": 200.0},
        ],
        [
            {"label": "TMT126", "intensity": 1000.0},
            {"label": "TMT127N", "intensity": 2000.0},
        ],
    )

    dataset = Dataset(tmp_path, file_prefix="z")
    try:
        mdata = build_mudata(
            dataset,
            intensity_label="TMT127N",
            modalities=["precursors"],
        )
    finally:
        dataset.close()

    precursor = mdata.mod["precursors"]
    assert list(precursor.obs_names) == ["run_01"]
    assert list(precursor.obs["sample_accession"]) == ["z_TMT127N"]
    np.testing.assert_allclose(precursor.X.toarray()[:, 0], [200.0])


def _write_multi_run_bundle(tmp_path, prefix, runs, sample_label=None):
    """Write feature/pg/run parquet for arbitrary run x channel layouts.

    Parameters
    ----------
    runs : list of (run_file_name, [(label, feature_intensity, protein_intensity), ...])
        One entry per MS run, each carrying one or more channels.
    sample_label : str, optional
        Force the ``run.samples[].label`` to this value (used to reproduce the
        label-free case where the intensity label "LFQ" does not equal the SDRF
        sample label "label free sample"). Defaults to the channel label.
    """
    features, pgs, run_records = [], [], []
    for run_name, channels in runs:
        feat_int = [{"label": lab, "intensity": fi} for lab, fi, _ in channels]
        prot_int = [{"label": lab, "intensity": pi} for lab, _, pi in channels]
        features.append(make_feature_record(run_file_name=run_name, intensities=feat_int))
        pgs.append(make_pg_record(run_file_name=run_name, intensities=prot_int))
        samples = [
            {
                "sample_accession": f"{prefix}-{run_name}-{lab}",
                "label": sample_label if sample_label is not None else lab,
                "biological_replicate": idx,
                "technical_replicate": 1,
            }
            for idx, (lab, _, _) in enumerate(channels, start=1)
        ]
        record = make_run_record(run_accession=f"assay_{run_name}", run_file_name=run_name)
        record["samples"] = samples
        run_records.append(record)

    with FeatureWriter(tmp_path / f"{prefix}.feature.parquet") as writer:
        writer.write_batch(features)
    with PgWriter(tmp_path / f"{prefix}.pg.parquet") as writer:
        writer.write_batch(pgs)
    with RunWriter(tmp_path / f"{prefix}.run.parquet") as writer:
        writer.write_batch(run_records)


def test_build_mudata_tmt_default_expands_all_channels(tmp_path):
    """Multiplexed (TMT) data must expand obs over run x channel by default.

    Regression: build_mudata auto-detected ONE label (e.g. TMT126), collapsing
    an 11-plex run to a single channel with every sample mapped to Sample-1.
    """
    _write_multi_run_bundle(
        tmp_path,
        "tmt",
        runs=[
            ("run_01", [("TMT126", 100.0, 1000.0), ("TMT127N", 200.0, 2000.0), ("TMT128N", 300.0, 3000.0)]),
            ("run_02", [("TMT126", 400.0, 4000.0), ("TMT127N", 500.0, 5000.0), ("TMT128N", 600.0, 6000.0)]),
        ],
    )

    dataset = Dataset(tmp_path, file_prefix="tmt")
    try:
        mdata = build_mudata(dataset, modalities=["precursors", "proteins"])
    finally:
        dataset.close()

    precursor = mdata.mod["precursors"]
    protein = mdata.mod["proteins"]

    # obs = runs x channels = 2 x 3 = 6, not 2 collapsed runs.
    assert precursor.n_obs == 6
    assert protein.n_obs == 6
    assert set(precursor.obs["intensity_label"]) == {"TMT126", "TMT127N", "TMT128N"}
    assert set(protein.obs["intensity_label"]) == {"TMT126", "TMT127N", "TMT128N"}

    # Each (run, channel) maps to its own real sample_accession (not all Sample-1).
    assert precursor.obs["sample_accession"].nunique() == 6
    expected = {
        ("run_01", "TMT126"): "tmt-run_01-TMT126",
        ("run_01", "TMT127N"): "tmt-run_01-TMT127N",
        ("run_02", "TMT128N"): "tmt-run_02-TMT128N",
    }
    lookup = {
        (r, lab): acc
        for r, lab, acc in zip(
            precursor.obs["run_file_name"],
            precursor.obs["intensity_label"],
            precursor.obs["sample_accession"],
        )
    }
    for key, acc in expected.items():
        assert lookup[key] == acc


def test_build_mudata_lfq_default_stays_run_level(tmp_path):
    """Label-free data must stay obs = runs with a single LFQ label.

    The intensity label "LFQ" intentionally differs from the SDRF sample label
    "label free sample"; sample_accession must still resolve per run.
    """
    _write_multi_run_bundle(
        tmp_path,
        "lfq",
        runs=[
            ("run_01", [("LFQ", 100.0, 1000.0)]),
            ("run_02", [("LFQ", 200.0, 2000.0)]),
        ],
        sample_label="label free sample",
    )

    dataset = Dataset(tmp_path, file_prefix="lfq")
    try:
        mdata = build_mudata(dataset, modalities=["precursors", "proteins"])
    finally:
        dataset.close()

    precursor = mdata.mod["precursors"]
    assert precursor.n_obs == 2
    assert list(precursor.obs_names) == ["run_01", "run_02"]
    assert list(precursor.obs["sample_accession"]) == ["lfq-run_01-LFQ", "lfq-run_02-LFQ"]


def test_build_mudata_copies_modality_columns_to_the_global_axes(tmp_path):
    """mudata 0.4 no longer copies modality obs/var columns to the MuData's own; the build does, under every version."""
    _write_multi_run_bundle(tmp_path, "lfq", runs=[("run_01", [("LFQ", 100.0, 1000.0)])], sample_label="label free sample")

    dataset = Dataset(tmp_path, file_prefix="lfq")
    try:
        mdata = build_mudata(dataset, modalities=["precursors", "proteins"])
    finally:
        dataset.close()

    assert list(mdata.obs["precursors:sample_accession"]) == ["lfq-run_01-LFQ"]
    assert list(mdata.obs["proteins:sample_accession"]) == ["lfq-run_01-LFQ"]
    assert mdata.var["proteins:anchor_protein"].dropna().tolist() == ["P12345"]


def test_run_without_optional_columns_keeps_sample_metadata(tmp_path):
    """fraction and instrument may be absent from run (bigbio/qpx#356); readers fill them with null."""
    _write_quant_bundle(
        tmp_path,
        "z",
        [{"label": "TMT126", "intensity": 100.0}, {"label": "TMT127N", "intensity": 200.0}],
        [{"label": "TMT126", "intensity": 1000.0}, {"label": "TMT127N", "intensity": 2000.0}],
    )
    run_path = tmp_path / "z.run.parquet"
    pq.write_table(pq.read_table(run_path, columns=["run_accession", "run_file_name", "samples"]), run_path)

    dataset = Dataset(tmp_path, file_prefix="z")
    try:
        precursor = build_mudata(dataset, modalities=["precursors"]).mod["precursors"]
        quantified = dataset.feature.for_quantification(dataset).to_df()
    finally:
        dataset.close()

    assert list(precursor.obs["sample_accession"]) == ["z_TMT126", "z_TMT127N"]
    assert {"fraction", "instrument"} <= set(precursor.obs.columns)
    assert sorted(quantified["sample_accession"]) == ["z_TMT126", "z_TMT127N"]
    assert quantified["fraction"].isna().all()


def test_build_mudata_lfq_all_labels_keeps_sample_accession(tmp_path):
    """all_intensity_labels=True (orchestrator path) must not drop LFQ metadata.

    Regression: the intensity label "LFQ" never matches the sample label
    "label free sample", so the all-labels branch produced obs without any
    sample_accession/run_accession columns.
    """
    _write_multi_run_bundle(
        tmp_path,
        "lfq",
        runs=[
            ("run_01", [("LFQ", 100.0, 1000.0)]),
            ("run_02", [("LFQ", 200.0, 2000.0)]),
        ],
        sample_label="label free sample",
    )

    dataset = Dataset(tmp_path, file_prefix="lfq")
    try:
        mdata = build_mudata(dataset, all_intensity_labels=True, modalities=["precursors"])
    finally:
        dataset.close()

    precursor = mdata.mod["precursors"]
    assert "sample_accession" in precursor.obs.columns
    assert list(precursor.obs["sample_accession"]) == ["lfq-run_01-LFQ", "lfq-run_02-LFQ"]


def test_precursor_queries_match_label_entries(tmp_path):
    """The intensities struct is {label, intensity}; the precursor queries must match its rows."""
    _write_multi_run_bundle(
        tmp_path,
        "tmt",
        runs=[("run_01", [("TMT126", 100.0, 1000.0), ("TMT127N", 200.0, 2000.0)])],
    )

    dataset = Dataset(tmp_path, file_prefix="tmt")
    try:
        # The label queries must actually match rows (non-empty intensity matrix).
        mdata = build_mudata(dataset, modalities=["precursors"])
        assert mdata.mod["precursors"].X.nnz > 0
    finally:
        dataset.close()


def test_build_mudata_feature_mapping_survives_third_modality(tmp_path):
    """bigbio/qpx#252: ``varp['feature_mapping']`` was sized against only
    precursors+proteins, so with a 3rd modality present the assignment raised
    'incorrect shape' and was silently swallowed. The mapping must be built
    against the full global var axis and be present + correct."""
    import scipy.sparse as _sp

    _write_quant_bundle(
        tmp_path,
        "m3",
        [{"label": "LFQ", "intensity": 100.0}],
        [{"label": "LFQ", "intensity": 1000.0}],
    )
    # 3rd modality: an absolute-expression AnnData (<prefix>.pe.h5ad) with its
    # own var axis, disjoint names from the protein accessions.
    expr = anndata.AnnData(
        X=np.array([[1.0, 2.0, 3.0, 4.0]], dtype=float),
        var=pd.DataFrame(index=["G1", "G2", "G3", "G4"]),
    )
    expr.write_h5ad(tmp_path / "m3.pe.h5ad")

    dataset = Dataset(tmp_path, file_prefix="m3")
    try:
        mdata = build_mudata(dataset, modalities=["precursors", "proteins", "expression"])
    finally:
        dataset.close()

    assert "expression" in mdata.mod, "3rd modality must be built for this regression"
    # The axis is genuinely larger than precursors+proteins alone.
    assert mdata.n_vars > mdata.mod["precursors"].n_vars + mdata.mod["proteins"].n_vars

    assert "feature_mapping" in mdata.varp, "feature_mapping must NOT be silently dropped"
    mapping = mdata.varp["feature_mapping"]
    assert mapping.shape == (mdata.n_vars, mdata.n_vars)

    # The PEPTIDEK|2 <-> P12345 precursor/protein link is set at the correct
    # global positions (per-modality offsets on the global axis).
    offsets = {}
    running = 0
    for name, adata in mdata.mod.items():
        offsets[name] = running
        running += adata.n_vars
    prec_pos = offsets["precursors"] + list(mdata.mod["precursors"].var_names).index("PEPTIDEK|2")
    prot_pos = offsets["proteins"] + list(mdata.mod["proteins"].var_names).index("P12345")
    csr = _sp.csr_matrix(mapping)
    assert csr[prec_pos, prot_pos]
    assert csr[prot_pos, prec_pos]
    assert csr.nnz == 2


def _arrow_pivot(
    table: pa.Table, row_col: str, col_col: str, value_col: str, row_index: pd.Index, col_index: pd.Index
) -> sparse.csr_matrix:
    """The pivot the modality builders make of *table*'s columns, summing the rows of one cell."""
    values = table.column(value_col).to_numpy(zero_copy_only=False).astype(np.float32)
    row_pos = _dictionary_positions(table.column(row_col), row_index)
    col_pos = _dictionary_positions(table.column(col_col), col_index)
    return _pivot_positions(row_pos, col_pos, values, (len(row_index), len(col_index)), "sum")[0]


class TestArrowPivotEquivalence:
    """The Arrow pivot path must produce exactly what the pandas path produced.

    The Arrow path exists only for speed: on a large experiment the pandas path
    hashed one Python string per row (hundreds of millions of them) and copied the
    whole frame to build observation_id. Dictionary-encoding does the same work
    once per distinct value, so these must stay bit-identical.
    """

    @staticmethod
    def _frame():
        return pd.DataFrame(
            {
                "observation_id": ["r2|L", "r1|L", "r1|L", "r3|L", "r2|L"],
                "precursor_id": ["PEP|2", "PEP|2", "PEP|3", "OTHER|2", "OTHER|2"],
                "intensity": [10.0, 20.0, 30.0, 40.0, 50.0],
            }
        )

    def test_matches_pandas_pivot(self):
        """The Arrow pivot produces the same sparse matrix as pandas."""
        import pyarrow as pa

        df = self._frame()
        rows = pd.Index(sorted(df["observation_id"].unique()), name="observation_id")
        cols = pd.Index(sorted(df["precursor_id"].unique()), name="precursor_id")

        expected = _pivot_to_sparse(df, "observation_id", "precursor_id", "intensity", rows, cols)
        actual = _arrow_pivot(pa.Table.from_pandas(df), "observation_id", "precursor_id", "intensity", rows, cols)

        assert actual.shape == expected.shape
        assert (actual != expected).nnz == 0

    def test_unmatched_keys_are_dropped_not_misplaced(self):
        """A value absent from the index must be dropped, exactly as get_indexer does."""
        import pyarrow as pa

        df = self._frame()
        rows = pd.Index(["r1|L", "r2|L"], name="observation_id")  # r3|L deliberately absent
        cols = pd.Index(sorted(df["precursor_id"].unique()), name="precursor_id")

        expected = _pivot_to_sparse(df, "observation_id", "precursor_id", "intensity", rows, cols)
        actual = _arrow_pivot(pa.Table.from_pandas(df), "observation_id", "precursor_id", "intensity", rows, cols)

        assert (actual != expected).nnz == 0
        assert actual.sum() == pytest.approx(110.0)  # 40.0 from the dropped r3 row is gone

    def test_null_keys_are_dropped_before_dictionary_lookup(self):
        """A null Arrow dictionary code is unmatched, not a NumPy index."""
        import pyarrow as pa

        df = pd.DataFrame(
            {
                "observation_id": ["r1|L", None],
                "precursor_id": ["PEP|2", "PEP|2"],
                "intensity": [10.0, 20.0],
            }
        )
        rows = pd.Index(["r1|L"], name="observation_id")
        cols = pd.Index(["PEP|2"], name="precursor_id")

        expected = _pivot_to_sparse(df, "observation_id", "precursor_id", "intensity", rows, cols)
        actual = _arrow_pivot(pa.Table.from_pandas(df), "observation_id", "precursor_id", "intensity", rows, cols)

        assert (actual != expected).nnz == 0
        assert actual.sum() == pytest.approx(10.0)

    def test_axis_matches_pandas(self):
        """Arrow distinct values match pandas sorting, and each row finds its own value."""
        import pyarrow as pa

        from qpx.mudata import _axis

        df = self._frame()
        index, positions = _axis(pa.Table.from_pandas(df).column("precursor_id"), "precursor_id")

        assert list(index) == sorted(df["precursor_id"].unique())
        assert index.name == "precursor_id"
        assert list(index[positions]) == list(df["precursor_id"])

    def test_prepare_observations_arrow(self):
        """Every run/label pair becomes one sorted observation with its lookup keys."""
        import pyarrow as pa

        from qpx.mudata import _prepare_observations_arrow

        df = pd.DataFrame(
            {
                "run_file_name": ["r2", "r1", "r1"],
                "intensity_label": ["L", "L", "M"],
                "precursor_id": ["PEP|2", "PEP|2", "PEP|3"],
                "intensity": [1.0, 2.0, 3.0],
            }
        )
        arrow_index, arrow_keys, positions = _prepare_observations_arrow(pa.Table.from_pandas(df), None)

        assert list(arrow_index) == ["r1|L", "r1|M", "r2|L"]
        assert positions.tolist() == [2, 0, 1]
        assert list(arrow_keys["run_file_name"]) == ["r1", "r1", "r2"]
        assert list(arrow_keys["intensity_label"]) == ["L", "M", "L"]


def test_protein_var_gene_names_serialise_when_every_gene_is_null(tmp_path):
    """All-NULL gg_names must still write to h5mu.

    TMT datasets whose consensusXML carries no GN= descriptions come back with
    gg_names NULL on every row, so the gene_name column is inferred as float64
    (all NaN) and h5py refuses it: "Can't implicitly convert non-string objects
    to strings" (seen on MSV000085836, 4.89M protein rows).
    """
    with FeatureWriter(tmp_path / "g.feature.parquet") as writer:
        writer.write_batch([make_feature_record(intensities=[{"label": "TMT126", "intensity": 10.0}])])

    pg = make_pg_record(intensities=[{"label": "TMT126", "intensity": 100.0}])
    pg["gg_names"] = None
    with PgWriter(tmp_path / "g.pg.parquet") as writer:
        writer.write_batch([pg])

    run = make_run_record()
    run["samples"] = [
        {
            "sample_accession": "g_TMT126",
            "label": "TMT126",
            "biological_replicate": 1,
            "technical_replicate": 1,
        }
    ]
    with RunWriter(tmp_path / "g.run.parquet") as writer:
        writer.write_batch([run])

    dataset = Dataset(tmp_path, file_prefix="g")
    try:
        mdata = build_mudata(dataset, intensity_label="TMT126", modalities=["proteins"])
        gene_names = mdata.mod["proteins"].var["gene_name"]
        assert list(gene_names) == [""]
        assert all(isinstance(value, str) for value in gene_names)
        mdata.write(str(tmp_path / "g.h5mu"))
    finally:
        dataset.close()

    assert (tmp_path / "g.h5mu").exists()


class TestCodesAcrossChunks:
    """A column is encoded chunk by chunk onto one dictionary, never combined.

    A string ChunkedArray over 2 GiB cannot be combined with int32 offsets.
    MSV000085836 (TMT, 552 runs x 10 channels) hit this: the multiplexed
    observation path combined run_file_name, which repeats a long filename once
    per channel per precursor. build_mudata caught the error and returned a
    MuData with no `precursors` modality, so the pipeline wrote a silently
    incomplete h5mu and exited 0 (bigbio/qpx#316).
    """

    def test_codes_index_one_dictionary_across_chunks(self):
        from qpx.mudata import _codes

        codes, values = _codes(pa.chunked_array([pa.array(["b", None]), pa.array(["a", "b"])]))

        assert values == ["b", "a"]
        assert codes.tolist() == [0, -1, 1, 0]

    def test_a_dictionary_per_chunk_is_read_through(self):
        """dictionary_encode returns a dictionary column as it is, with a dictionary per chunk."""
        from qpx.mudata import _codes

        column = pa.chunked_array([pa.array(["b", "a"]).dictionary_encode(), pa.array(["c", "a"]).dictionary_encode()])
        codes, values = _codes(column)

        assert [values[code] for code in codes] == ["b", "a", "c", "a"]

    def test_an_empty_column_has_no_codes(self):
        from qpx.mudata import _codes

        codes, values = _codes(pa.chunked_array([pa.array([], pa.string())]))

        assert codes.tolist() == []
        assert values == []

    @pytest.mark.large_data
    def test_encodes_a_column_past_the_int32_offset_limit(self):
        """The real failure. Allocates ~2.4 GB, so it is opt-in.

        Run with: pytest -m large_data tests/unit/test_mudata.py
        """
        from qpx.mudata import _codes

        value = "x" * (1 << 20)  # 1 MiB per value
        chunk = pa.array([value] * 800)  # ~800 MiB per chunk
        col = pa.chunked_array([chunk] * 3)  # 2.4 GB total > 2 GiB int32 limit

        with pytest.raises(pa.ArrowInvalid, match="offset overflow"):
            col.combine_chunks()

        codes, values = _codes(col)

        assert values == [value]
        assert codes.tolist() == [0] * 2400


class TestFailedModalitiesAreReported:
    """A modality that fails to build must leave a trace a caller can branch on.

    _try_build_modality logs and continues, so a MuData missing `precursors`
    looked identical to one that never had it. MSV000085836 shipped an h5mu with
    proteins and no precursors, reported as success (bigbio/qpx#316).
    """

    @pytest.mark.parametrize("modalities", [None, ["precursors", "proteins"]], ids=["default", "explicit"])
    @pytest.mark.parametrize(
        ("missing_structure", "remaining_modality", "missing_modality"),
        [("feature", "proteins", "precursors"), ("pg", "precursors", "proteins")],
    )
    def test_absent_sources_fail_only_when_explicitly_requested(
        self, dataset_dir, modalities, missing_structure, remaining_modality, missing_modality
    ):
        (dataset_dir / f"exp.{missing_structure}.parquet").unlink()

        with Dataset(dataset_dir, duckdb_threads=24) as dataset:
            mdata = build_mudata(dataset, modalities=modalities)

        assert set(mdata.mod) == {remaining_modality}
        expected_failures = {missing_modality} if modalities is not None else set()
        assert set(mdata.uns["qpx_failed_modalities"]) == expected_failures

    def test_default_build_records_failure_of_an_available_modality(self, dataset_dir, monkeypatch):
        def fail(*_args, **_kwargs):
            raise ValueError("Cannot build the available feature data")

        monkeypatch.setattr("qpx.mudata._build_precursor_adata", fail)

        with Dataset(dataset_dir, duckdb_threads=24) as dataset:
            mdata = build_mudata(dataset)

        assert set(mdata.mod) == {"proteins"}
        assert mdata.uns["qpx_failed_modalities"] == {"precursors": "ValueError: Cannot build the available feature data"}

    def test_records_the_reason_a_modality_failed(self):
        from qpx.mudata import _try_build_modality

        mod, failures = {}, {}

        def boom():
            raise ValueError("offset overflow while concatenating arrays")

        _try_build_modality("precursors", boom, mod, failures)

        assert "precursors" not in mod
        assert "precursors" in failures
        assert "offset overflow" in failures["precursors"]
        assert failures["precursors"].startswith("ValueError")

    def test_records_nothing_when_the_build_succeeds(self):
        from qpx.mudata import _try_build_modality

        mod, failures = {}, {}
        _try_build_modality("proteins", lambda: SimpleNamespace(n_obs=3), mod, failures)

        assert "proteins" in mod
        assert failures == {}

    def test_an_empty_modality_is_not_a_failure(self):
        """A view with no rows is skipped, but nothing went wrong — don't claim it did."""
        from qpx.mudata import _try_build_modality

        mod, failures = {}, {}
        _try_build_modality("differential", lambda: SimpleNamespace(n_obs=0), mod, failures)

        assert mod == {}
        assert failures == {}

    def test_failures_survive_the_h5mu_round_trip(self, tmp_path):
        import anndata as ad
        import mudata as mu

        adata = ad.AnnData(
            X=np.zeros((2, 2), dtype=np.float32),
            var=pd.DataFrame(index=["v1", "v2"]),
        )
        mdata = mu.MuData({"proteins": adata})
        mdata.uns["qpx_failed_modalities"] = {"precursors": "ArrowInvalid: offset overflow"}
        path = tmp_path / "d.h5mu"
        mdata.write(str(path))

        reloaded = mu.read_h5mu(str(path))

        assert reloaded.uns["qpx_failed_modalities"]["precursors"].startswith("ArrowInvalid")


def test_pivot_stores_no_cell_for_a_null_quantity():
    """A null means not measured and stores nothing, while a measured zero stays stored."""
    table = pa.table(
        {
            "row": pa.array(["a", "b", "c"]).dictionary_encode(),
            "col": pa.array(["s1", "s1", "s1"]).dictionary_encode(),
            "value": pa.array([1.5, None, 0.0], type=pa.float32()),
        }
    )

    matrix = _arrow_pivot(table, "row", "col", "value", pd.Index(["a", "b", "c"]), pd.Index(["s1"])).tocoo()

    assert sorted(zip(matrix.row.tolist(), matrix.data.tolist())) == [(0, 1.5), (2, 0.0)]


def test_threaded_deflate_writes_the_file_hdf5_writes(tmp_path, monkeypatch):
    """Chunks deflated on threads make the h5mu that HDF5's own deflate makes, byte for byte."""
    import zlib

    import h5py

    from qpx import mudata as qpx_mudata

    rng = np.random.default_rng(0)
    matrix = sparse.random(49, 20_011, density=0.1, format="csr", dtype=np.float32, random_state=rng)
    mdata = mudata.MuData({"precursors": anndata.AnnData(matrix)})
    plain, threaded = tmp_path / "plain.h5mu", tmp_path / "threaded.h5mu"
    mdata.write(str(plain), compression="gzip", compression_opts=4)

    deflated = []
    compress = zlib.compress
    monkeypatch.setattr(zlib, "compress", lambda data, level: deflated.append(level) or compress(data, level))
    monkeypatch.setattr(qpx_mudata, "_THREADED_DEFLATE_MIN_BYTES", 0)
    create_dataset = h5py.Group.create_dataset
    with qpx_mudata._deflate_on_threads(4):
        mdata.write(str(threaded), compression="gzip", compression_opts=4)

    assert h5py.Group.create_dataset is create_dataset
    with h5py.File(threaded) as written:
        values = written["mod/precursors/X/data"]
        # Several chunks, the last of them padded.
        assert values.shape[0] > values.chunks[0]
        assert values.shape[0] % values.chunks[0]
    assert len(deflated) > 3
    assert set(deflated) == {4}
    assert threaded.read_bytes() == plain.read_bytes()


def test_codes_of_chunks_encoded_apart_are_those_of_the_whole_column():
    """The chunks, encoded each on a thread, give the codes and the first-row order of values one encoding gives."""
    import pyarrow.compute as pc

    column = pa.chunked_array([["b", None, "a"], [], ["c", "a", None, "d"], ["d", "b", "e"]], pa.string())
    codes, values = _codes(column)
    whole = pc.dictionary_encode(pa.concat_arrays(column.chunks))
    assert values == whole.dictionary.to_pylist() == ["b", "a", "c", "d", "e"]
    assert codes.tolist() == pc.fill_null(whole.indices, -1).to_pylist()
