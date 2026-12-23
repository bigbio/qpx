"""Flat q-values and group keys are the same whichever writer path and producer filled them."""

import tracemalloc

import duckdb
import numpy as np
import pyarrow.parquet as pq
import pytest

import qpx
from qpx.core.data.identity import derive_id
from qpx.writers.derived import is_psm_qvalue
from qpx.writers.feature import FeatureWriter
from qpx.writers.pg import PgWriter
from qpx.writers.psm import PsmWriter
from tests.conftest import make_feature_record as _base_feature
from tests.conftest import make_psm_record as _base_psm


def make_psm_record(**fields):
    return {**_base_psm(), **fields}


def make_feature_record(**fields):
    return {**_base_feature(), **fields}


def _score(name, value):
    return {"score_name": name, "score_value": value, "higher_better": False}


@pytest.mark.parametrize(
    "name, expected",
    [
        ("qvalue", True),
        ("q_value", True),
        ("psm_level_qvalue", True),
        ("percolator_q_value", True),
        ("ms_gf_qvalue", True),
        ("peptide_level_qvalue", False),
        ("global_qvalue", False),
        ("pg_qvalue", False),
        ("diann_lib_qvalue", False),
        ("andromeda_score", False),
    ],
)
def test_psm_qvalue_names(name, expected):
    assert is_psm_qvalue(name) is expected


def test_psm_writer_fills_qvalue_under_any_source_name(tmp_path):
    records = [
        make_psm_record(run_file_name=f"run{i}", scan=[i], additional_scores=scores)
        for i, scores in enumerate(
            [
                [_score("q-value", 0.02)],
                [_score("peptide_level_qvalue", 0.5), _score("percolator_q_value", 0.03)],
                [_score("andromeda_score", 90.0)],
                None,
            ]
        )
    ]
    path = tmp_path / "x.psm.parquet"
    with PsmWriter(path) as writer:
        writer.write_batch(records)
    values = pq.read_table(path, columns=["qvalue"]).column("qvalue").to_pylist()
    assert values == [0.02, 0.03, None, None]


def test_feature_writer_fills_each_level(tmp_path):
    record = make_feature_record(
        additional_scores=[_score("precursor_qvalue", 0.01), _score("global_qvalue", 0.02), _score("peptide_level_qvalue", 0.03)],
    )
    path = tmp_path / "x.feature.parquet"
    with FeatureWriter(path) as writer:
        writer.write_batch([record])
    (row,) = pq.read_table(path, columns=["precursor_qvalue", "global_qvalue", "peptide_qvalue"]).to_pylist()
    assert row == {"precursor_qvalue": 0.01, "global_qvalue": 0.02, "peptide_qvalue": 0.03}


def test_a_value_the_producer_typed_wins(tmp_path):
    record = make_feature_record(peptide_qvalue=0.001, additional_scores=[_score("peptide_level_qvalue", 0.03)])
    path = tmp_path / "x.feature.parquet"
    with FeatureWriter(path) as writer:
        writer.write_table(FeatureWriter(path.with_suffix(".unused")).align_table_to_schema(_table([record])))
    assert pq.read_table(path, columns=["peptide_qvalue"]).column("peptide_qvalue").to_pylist() == [0.001]


@pytest.mark.parametrize(
    "writer_class,make_record,column,alias",
    [
        (FeatureWriter, make_feature_record, "peptide_qvalue", "peptide_level_qvalue"),
        (FeatureWriter, make_feature_record, "precursor_qvalue", "q_value"),
        (FeatureWriter, make_feature_record, "global_qvalue", "diann_global_qvalue"),
        (PsmWriter, make_psm_record, "qvalue", "percolator_q_value"),
    ],
)
def test_writer_removes_only_duplicate_typed_qvalues(tmp_path, writer_class, make_record, column, alias):
    """Canonical equal scores move to typed columns; aliases, differing values and null lists remain."""
    inputs = [
        (None, [_score(column, 0.01), _score(alias, 0.01)]),
        (0.02, [_score(column, 0.03), _score(alias, 0.02)]),
        (None, None),
        (None, [_score(column, 0.04)]),
        (None, []),
        (None, [_score(column.upper(), 0.05)]),
    ]
    records = [
        make_record(run_file_name=f"run{i}", additional_scores=scores, **{column: value})
        for i, (value, scores) in enumerate(inputs)
    ]
    path = tmp_path / "typed.parquet"
    with writer_class(path) as writer:
        writer.write_batch(records)
    table = pq.read_table(path)
    assert table.column(column).to_pylist() == [0.01, 0.02, None, 0.04, None, 0.05]
    assert table.column("additional_scores").to_pylist() == [
        [_score(alias, 0.01)],
        [_score(column, 0.03), _score(alias, 0.02)],
        None,
        [],
        [],
        [],
    ]


def _table(records, writer_class=FeatureWriter):
    import pyarrow as pa

    relaxed = pa.schema([field.with_nullable(True) for field in writer_class.view_schema().get_arrow_schema()])
    return pa.Table.from_pylist(records, schema=relaxed)


def _numpy_memory():
    """The bytes that numpy arrays hold, of those allocated since tracemalloc started."""
    arrays = tracemalloc.DomainFilter(True, np.lib.tracemalloc_domain)
    return sum(trace.size for trace in tracemalloc.take_snapshot().filter_traces([arrays]).traces)


@pytest.mark.parametrize(
    "writer_class,make_record,column",
    [(FeatureWriter, make_feature_record, "global_qvalue"), (PsmWriter, make_psm_record, "qvalue")],
)
def test_derived_columns_hold_no_numpy_memory(writer_class, make_record, column):
    """Freeing it takes the GIL: an Arrow thread that freed a written table last hung or aborted a process that was exiting."""
    scores = [_score(column, 0.01), _score("hyperscore", 5.0)]
    table = _table([make_record(scan=[index], additional_scores=scores) for index in range(4096)], writer_class)
    traced = tracemalloc.is_tracing()
    tracemalloc.start()
    try:
        before = _numpy_memory()
        derived = writer_class.derive_ids(table)
        held = _numpy_memory() - before
    finally:
        if not traced:
            tracemalloc.stop()
    assert derived["additional_scores"][0].as_py() == [_score("hyperscore", 5.0)]
    # Less than a byte per row: only the small blocks that numpy keeps for its next arrays.
    assert held < table.num_rows


def test_group_id_is_the_hash_of_the_sorted_membership(tmp_path):
    feature_path, pg_path = tmp_path / "x.feature.parquet", tmp_path / "x.pg.parquet"
    members = [{"accession": acc, "start": None, "end": None, "pre": None, "post": None} for acc in ("P2", "P1")]
    with FeatureWriter(feature_path) as writer:
        writer.write_batch([make_feature_record(pg_accessions=members, anchor_protein="P2")])
    with PgWriter(pg_path) as writer:
        writer.write_batch(
            [
                {
                    "pg_accessions": ["P1", "P2"],
                    "anchor_protein": "P1",
                    "grouped_runs": ["run"],
                    "intensities": [{"label": "LFQ", "intensity": 1.0}],
                    "peptides": [{"protein_name": "P1", "peptide_count": 1}],
                    "is_decoy": False,
                    "contaminant": False,
                }
            ]
        )
    expected = derive_id([["P1", "P2"]])
    assert pq.read_table(feature_path, columns=["pg_group_id"]).column("pg_group_id").to_pylist() == [expected]
    assert pq.read_table(pg_path, columns=["pg_group_id"]).column("pg_group_id").to_pylist() == [expected]


def _link_dataset(path):
    lfq = [{"label": "LFQ", "intensity": 1.0}]
    members = [{"accession": acc, "start": None, "end": None, "pre": None, "post": None} for acc in ("P2", "P1")]
    with FeatureWriter(path / "x.feature.parquet") as writer:
        writer.write_batch(
            [
                make_feature_record(
                    pg_accessions=members,
                    anchor_protein="P1",
                    run_file_name="run",
                    peptidoform="AK",
                    sequence="AK",
                    intensities=lfq,
                ),
                make_feature_record(
                    pg_accessions=members[:1],
                    anchor_protein="P2",
                    run_file_name="run",
                    peptidoform="CK",
                    sequence="CK",
                    intensities=lfq,
                ),
            ]
        )
    with PgWriter(path / "x.pg.parquet") as writer:
        writer.write_batch(
            [
                {
                    "pg_accessions": accessions,
                    "anchor_protein": accessions[0],
                    "grouped_runs": ["run"],
                    "intensities": [{"label": "LFQ", "intensity": 1.0}],
                    "peptides": [{"protein_name": accessions[0], "peptide_count": 1}],
                    "is_decoy": False,
                    "contaminant": False,
                }
                for accessions in (["P1", "P2"], ["P2"])
            ]
        )


def test_link_feature_pg_of_one_group_matches_the_full_link(tmp_path):
    _link_dataset(tmp_path)
    with qpx.open_dataset(str(tmp_path)) as ds:
        full = ds.link_feature_pg().to_df()
        one = ds.link_feature_pg(group=["P2", "P1"]).to_df()
        pg_id = ds.sql("SELECT pg_id FROM pg WHERE len(pg_accessions) = 2").fetchone()[0]
    assert len(full) == 2
    assert one["pg_id"].tolist() == [pg_id]
    assert one["feature_id"].tolist() == full[full["pg_id"] == pg_id]["feature_id"].tolist()


def test_confident_filters_on_the_typed_column(tmp_path):
    path = tmp_path / "x.psm.parquet"
    records = [
        make_psm_record(run_file_name=f"run{i}", scan=[i], additional_scores=[_score("q_value", value)])
        for i, value in enumerate((0.001, 0.5))
    ]
    with PsmWriter(path) as writer:
        writer.write_batch(records)
    from qpx.core.data.psm import PSM

    assert PSM.from_file(path).confident().count() == 1
    assert duckdb.sql(f"SELECT COUNT(*) FROM '{path}' WHERE qvalue <= 0.01").fetchall() == [(1,)]
