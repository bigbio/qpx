"""Written files have row groups, a page index and encodings for selective reads, and relayout sorts them."""

import json
import os
import random
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.main import qpx_main
from qpx.dataset import Dataset
from qpx.transforms.mantissa import round_table
from qpx.transforms.relayout import DEFAULT_SORT_KEYS, relayout_dataset
from qpx.writers import encoding
from qpx.writers.encoding import ROW_GROUP_BYTES, ROW_GROUP_ROWS, SampledParquetWriter, parquet_write_options, row_group_rows
from qpx.writers.feature import FeatureWriter
from qpx.writers.fragment import FragmentWriter
from qpx.writers.mz import MzWriter
from qpx.writers.ontology import OntologyWriter
from qpx.writers.pg import PgWriter
from qpx.writers.psm import PsmWriter
from qpx.writers.run_batches import sort_run_batches
from qpx.writers.xic import XicWriter
from tests.conftest import make_feature_record, make_pg_record, make_psm_record, make_xic_record

REPORT = "tests/examples/spectronaut/small/spectronaut_report.tsv"


def _convert(tmp_path, *arguments):
    tmp_path.mkdir(exist_ok=True)
    out = tmp_path / "ds"
    result = CliRunner().invoke(
        qpx_main,
        ["convert", "spectronaut", "--report-path", REPORT, "--output-folder", str(out), "--output-prefix", "sn", *arguments],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output
    return out


def test_row_groups_are_capped_by_rows_and_bytes():
    small = pa.table({"a": pa.array(range(10), pa.int64())})
    large = pa.table({"a": pa.array(["x" * (10 * 1024 * 1024)] * 100)})

    assert row_group_rows(small) == ROW_GROUP_ROWS
    assert row_group_rows(large) * 10 * 1024 * 1024 <= ROW_GROUP_BYTES


def test_write_options_take_the_encoding_each_column_measures_smallest():
    """Each column gets the encoding that writes its sampled values smallest."""
    rng = random.Random(0)
    rows = 20_000
    sample = pa.table(
        {
            "feature_id": pa.array(range(rows), pa.int64()),
            "pg_id": pa.array([rng.getrandbits(63) for _ in range(rows)], pa.int64()),
            "rt": pa.array([rng.uniform(0, 7200) for _ in range(rows)], pa.float64()),
            "label": pa.array([rng.choice(["TMT126", "TMT127N", "TMT127C"]) for _ in range(rows)]),
        }
    )

    options = parquet_write_options(sample.schema, "zstd", sample=sample)

    # Ordinals delta-encode, hashes stay plain, continuous floats split, few distinct strings keep a dictionary.
    assert options["column_encoding"] == {"feature_id": "DELTA_BINARY_PACKED", "rt": "BYTE_STREAM_SPLIT"}
    assert options["use_dictionary"] == ["label"]
    assert options["compression_level"] == 9
    assert options["write_page_index"] is True


def test_write_options_without_rows_keep_the_default_dictionaries():
    """Without sampled rows the pyarrow default encodings stay."""
    options = parquet_write_options(pa.schema([("rt", pa.float64())]), "zstd")

    assert "use_dictionary" not in options
    assert "column_encoding" not in options


def test_sampled_writer_without_tables_writes_an_empty_file(tmp_path):
    """A writer closed before any table still leaves a valid empty file."""
    schema = pa.schema([("rt", pa.float64())])

    with SampledParquetWriter(tmp_path / "empty.parquet", schema, "zstd"):
        pass

    assert pq.read_table(tmp_path / "empty.parquet").schema.equals(schema)
    assert pq.read_metadata(tmp_path / "empty.parquet").num_rows == 0


def test_writers_produce_a_page_index(tmp_path):
    path = tmp_path / "ontology.parquet"
    with OntologyWriter(path) as writer:
        writer.write_batch([{"field_name": "charge", "view": "feature"}])

    column = pq.ParquetFile(path).metadata.row_group(0).column(0)

    assert column.has_offset_index


def test_rows_are_ordered_so_conversions_compare_equal(tmp_path):
    out = _convert(tmp_path)

    first = pq.read_table(out / "sn.pg.parquet")
    second = pq.read_table(_convert(tmp_path / "again").joinpath("sn.pg.parquet"))
    assert first.equals(second)
    assert pq.read_table(out / "sn.feature.parquet").equals(pq.read_table(tmp_path / "again" / "ds" / "sn.feature.parquet"))


def test_relayout_sorts_rows_renumbers_ids_and_refreshes_integrity(tmp_path):
    source = _convert(tmp_path, "--compute-integrity")
    target = tmp_path / "sorted"

    result = CliRunner().invoke(
        qpx_main,
        ["transform", "relayout", "--dataset", str(source), "--output-folder", str(target), "--row-group-size", "50"],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output

    after_file = pq.ParquetFile(target / "sn.feature.parquet")
    after = after_file.read()
    anchors = after.column("anchor_protein").to_pylist()
    assert anchors == sorted(anchors)
    assert after.column("feature_id").to_pylist() == list(range(1, after.num_rows + 1))
    assert after.schema.metadata[b"identity_source"] == b"provided"
    with Dataset(str(source), file_prefix="sn") as unsorted, Dataset(str(target), file_prefix="sn") as relayouted:
        before, read = unsorted.feature.to_arrow(), relayouted.feature.to_arrow()
    # Measured values are rounded as the footer states.
    plan = json.loads(after.schema.metadata[b"qpx.mantissa_bits"])
    assert (plan["intensities.intensity"], plan["rt"]) == (12, 16)
    before = round_table(before, plan)
    values = [name for name in before.schema.names if name != "feature_id"]
    read_rows, before_rows = (table.select(values).to_pylist() for table in (read, before))
    assert sorted(map(repr, read_rows)) == sorted(map(repr, before_rows))
    assert read.schema.equals(before.schema)
    assert after.schema.metadata[b"qpx.sort_order"] == b"anchor_protein,peptidoform,charge,run_file_name"
    assert after_file.metadata.row_group(0).num_rows == 50
    sorting = after_file.metadata.row_group(0).sorting_columns
    keys = ["anchor_protein", "peptidoform", "charge", "run_file_name"]
    assert [after_file.schema.column(column.column_index).path for column in sorting] == keys
    # sorting_columns cannot name the list column grouped_runs, so it stops before it.
    pg_file = pq.ParquetFile(target / "sn.pg.parquet")
    assert pg_file.schema_arrow.metadata[b"qpx.sort_order"] == b"anchor_protein,grouped_runs,label"
    pg_sorting = pg_file.metadata.row_group(0).sorting_columns
    assert [pg_file.schema.column(column.column_index).path for column in pg_sorting] == ["anchor_protein"]
    with Dataset(str(target), file_prefix="sn") as dataset:
        assert not any(dataset.verify_integrity().values())


def _pg_in_run_order(folder, runs, proteins):
    """A pg view of every protein in every run, written run after run as a converter writes it."""
    folder.mkdir()
    with PgWriter(folder / "rb.pg.parquet") as writer:
        writer.write_batch([make_pg_record(anchor_protein=protein, run_file_name=run) for run in runs for protein in proteins])
    return folder / "rb.pg.parquet"


def test_run_batches_sort_proteins_within_batches_of_runs(tmp_path):
    """Runs in name order make batches of eight row groups; rows sort by protein within one, and relayout keeps the order."""
    runs, proteins = [f"run_{index:02d}" for index in range(10)], ["P3", "P1", "P2"]
    path = _pg_in_run_order(tmp_path / "converted", runs, proteins)
    before = pq.read_table(path)
    volatile = (b"ARROW:schema", b"uuid", b"creation_date")
    footer = {key: value for key, value in pq.read_metadata(path).metadata.items() if key not in volatile}

    sort_run_batches(path, "anchor_run", ("anchor_protein", "anchor_run", "label", "pg_id"), row_group_size=1)

    after = pq.read_table(path)
    # Three rows a run and eight a batch: a run belongs to the batch its first row falls in.
    batch = {run: 3 * index // 8 for index, run in enumerate(runs)}
    keys = [(batch[row["anchor_run"]], row["anchor_protein"], row["anchor_run"]) for row in after.to_pylist()]
    assert keys == sorted(keys)
    assert len({key[0] for key in keys}) == 4
    assert sorted(map(repr, after.to_pylist())) == sorted(map(repr, before.to_pylist()))
    assert footer.items() <= pq.read_metadata(path).metadata.items()

    # relayout cuts the same batches from the converter's order and from the writer's.
    for source in (path.parent, _pg_in_run_order(tmp_path / "unsorted", runs, proteins).parent):
        staging = tmp_path / f"staged_{source.name}"
        staging.mkdir()
        relayout_dataset(source, "rb", staging, {"pg": DEFAULT_SORT_KEYS["pg"]}, row_group_size=1)
        relayouted = pq.ParquetFile(staging / "rb.pg.parquet")
        order = relayouted.read(columns=["anchor_run", "anchor_protein"]).to_pylist()
        assert order == after.select(["anchor_run", "anchor_protein"]).to_pylist()
        assert relayouted.schema_arrow.metadata[b"qpx.sort_order"] == b"run_batch,anchor_protein,grouped_runs,label"
        assert not relayouted.metadata.row_group(0).sorting_columns


def test_run_batches_under_little_memory_hold_a_run_each(tmp_path):
    """With little memory for the sort, rows written protein after protein make a batch and row groups per run."""
    runs, proteins = [f"run_{index:02d}" for index in range(5)], ["P3", "P1", "P2"]
    path = tmp_path / "rb.pg.parquet"
    with PgWriter(path) as writer:
        writer.write_batch([make_pg_record(anchor_protein=protein, run_file_name=run) for protein in proteins for run in runs])

    sort_run_batches(path, "anchor_run", ("anchor_protein", "anchor_run", "label", "pg_id"), memory=1)

    after = pq.ParquetFile(path)
    rows = after.read(columns=["anchor_run", "anchor_protein"]).to_pylist()
    assert rows == [{"anchor_run": run, "anchor_protein": protein} for run in runs for protein in sorted(proteins)]
    assert after.metadata.num_row_groups == len(runs)


@pytest.mark.skipif(not os.path.isdir("/proc/self/fd"), reason="lists the open files in /proc")
def test_a_run_batch_sort_replaces_a_view_it_no_longer_holds_open(tmp_path, monkeypatch):
    """Windows refuses to replace a file that is open: the sort closes the view before its sorted copy replaces it."""
    path = tmp_path / "rb.pg.parquet"
    with PgWriter(path) as writer:
        writer.write_batch([make_pg_record(run_file_name=f"run_{index}") for index in range(3)])
    held = []
    replace = Path.replace

    def checked(self, target):
        files = (os.path.realpath(f"/proc/self/fd/{fd}") for fd in os.listdir("/proc/self/fd"))
        held.extend(file for file in files if file == os.path.realpath(target))
        return replace(self, target)

    monkeypatch.setattr(Path, "replace", checked)
    sort_run_batches(path, "anchor_run", ("anchor_protein", "anchor_run", "label", "pg_id"))
    assert held == []


def test_a_run_batch_sort_that_stops_leaves_the_view_and_nothing_beside_it(tmp_path, monkeypatch):
    """A sort stopped while it writes, as --max-memory stops one, leaves the view as it was and no parts beside it."""
    path = tmp_path / "rb.pg.parquet"
    with PgWriter(path) as writer:
        writer.write_batch(
            [make_pg_record(anchor_protein=protein, run_file_name=run) for protein in ("P2", "P1") for run in ("a", "b")]
        )
    before = path.read_bytes()

    def stop(*_args, **_kwargs):
        raise MemoryError("stopped")

    monkeypatch.setattr(SampledParquetWriter, "write_table", stop)
    with pytest.raises(MemoryError):
        sort_run_batches(path, "anchor_run", ("anchor_protein", "anchor_run", "label", "pg_id"))

    assert path.read_bytes() == before
    assert [entry.name for entry in tmp_path.iterdir()] == [path.name]


def test_relayout_row_groups_may_exceed_the_writers_default(tmp_path, monkeypatch):
    """--row-group-size is honoured above the default rows per group, made small here."""
    monkeypatch.setattr(encoding, "ROW_GROUP_ROWS", 20)
    source = _convert(tmp_path)
    target = tmp_path / "sorted"

    result = CliRunner().invoke(
        qpx_main,
        ["transform", "relayout", "--dataset", str(source), "--output-folder", str(target), "--row-group-size", "50"],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output

    assert pq.ParquetFile(target / "sn.feature.parquet").metadata.row_group(0).num_rows == 50


def test_relayout_refuses_a_column_it_cannot_sort_by(tmp_path):
    source = _convert(tmp_path)

    result = CliRunner().invoke(
        qpx_main,
        ["transform", "relayout", "--dataset", str(source), "--in-place", "--view", "feature", "--sort-by", "intensities"],
    )

    assert result.exit_code != 0
    assert "no sortable column named intensities" in result.output


def _linked_dataset(folder):
    """pg, feature and psm views out of sort order, linked by ids, with feature hardlinks.

    One PSM names a feature the view lacks and one names none.
    """
    folder.mkdir()
    anchors = {"CCCK": "P3", "AAAK": "P1", "BBBK": "P2"}
    with PgWriter(folder / "ds.pg.parquet") as writer:
        writer.write_batch([make_pg_record(anchor_protein=anchor, pg_accessions=[anchor]) for anchor in anchors.values()])
    pg = pq.read_table(folder / "ds.pg.parquet").to_pylist()
    pg_ids = {row["anchor_protein"]: row["pg_id"] for row in pg}

    def features(psm_ids):
        return [
            {
                **make_feature_record(sequence=peptide, peptidoform=peptide, anchor_protein=anchor),
                "pg_accessions": [{"accession": anchor, "start": None, "end": None}],
                "pg_ids": [pg_ids[anchor]],
                "psm_ids": psm_ids.get(peptide),
            }
            for peptide, anchor in anchors.items()
        ]

    with FeatureWriter(folder / "ds.feature.parquet") as writer:
        writer.write_batch(features({}))
    feature_ids = {row["peptidoform"]: row["feature_id"] for row in pq.read_table(folder / "ds.feature.parquet").to_pylist()}
    psms = [
        {**make_psm_record(sequence=peptide, peptidoform=peptide, scan=[scan]), "feature_id": feature_id}
        for scan, (peptide, feature_id) in enumerate([*feature_ids.items(), ("DDDK", 12345), ("EEEK", None)], start=1)
    ]
    with PsmWriter(folder / "ds.psm.parquet") as writer:
        writer.write_batch(psms)
    psm_ids = {row["peptidoform"]: [row["psm_id"]] for row in pq.read_table(folder / "ds.psm.parquet").to_pylist()}
    with FeatureWriter(folder / "ds.feature.parquet") as writer:
        writer.write_batch(features(psm_ids))
    return folder


def _relayout(source, target, *arguments):
    result = CliRunner().invoke(
        qpx_main,
        ["transform", "relayout", "--dataset", str(source), "--output-folder", str(target), *arguments],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize("partition_cols", [None, ["run_file_name", "feature_id"]], ids=["column", "partition-key"])
def test_relayout_refuses_partitioned_references_to_the_ids_it_renumbers(tmp_path, partition_cols):
    """A partitioned psm view would keep the old feature ids, in a column or in its folder names, so nothing is written."""
    source = _linked_dataset(tmp_path / "ds")
    PsmWriter.write_partitioned(pq.read_table(source / "ds.psm.parquet"), source / "psm", partition_cols=partition_cols)
    (source / "ds.psm.parquet").unlink()

    result = CliRunner().invoke(
        qpx_main,
        ["transform", "relayout", "--dataset", str(source), "--output-folder", str(tmp_path / "out"), "--view", "feature"],
    )

    assert result.exit_code != 0
    assert "Partitioned psm" in result.output
    assert not (tmp_path / "out").exists()


def test_relayout_takes_a_partitioned_view_without_the_ids_it_renumbers(tmp_path):
    """A partitioned psm view without feature_id holds no feature ids to keep."""
    source = _linked_dataset(tmp_path / "ds")
    table = pq.read_table(source / "ds.psm.parquet")
    (source / "psm" / "run_file_name=run_01").mkdir(parents=True)
    pq.write_table(table.drop_columns(["feature_id"]), source / "psm" / "run_file_name=run_01" / "part-0.parquet")
    (source / "ds.psm.parquet").unlink()

    result = CliRunner().invoke(
        qpx_main,
        ["transform", "relayout", "--dataset", str(source), "--output-folder", str(tmp_path / "out"), "--view", "feature"],
    )

    assert result.exit_code == 0, result.output


def test_relayout_sorts_features_within_run_batches(tmp_path):
    """Relayout groups feature rows into batches by run_file_name."""
    source = tmp_path / "features"
    source.mkdir()
    runs = [f"run_{index:02d}" for index in range(10)]
    peptides = ["CCCK", "AAAK", "VVVK"]
    with FeatureWriter(source / "rb.feature.parquet") as writer:
        writer.write_batch(
            [
                make_feature_record(sequence=peptide, peptidoform=peptide, run_file_name=run)
                for run in reversed(runs)
                for peptide in peptides
            ]
        )

    target = tmp_path / "sorted"
    sort_by = "run_batch,peptidoform,run_file_name"
    _relayout(source, target, "--view", "feature", "--sort-by", sort_by, "--row-group-size", "1")

    relayouted = pq.ParquetFile(target / "rb.feature.parquet")
    assert relayouted.schema_arrow.metadata[b"qpx.sort_order"] == sort_by.encode()
    # Three rows per run, with each run assigned to the eight-row batch where it starts.
    batches = (runs[:3], runs[3:6], runs[6:8], runs[8:])
    assert relayouted.read(columns=["run_file_name", "peptidoform"]).to_pylist() == [
        {"run_file_name": run, "peptidoform": peptide} for batch in batches for peptide in sorted(peptides) for run in batch
    ]


def test_relayout_sorts_a_view_of_one_batch_by_the_run_batch_alone(tmp_path):
    """--sort-by run_batch alone sorts mz, whose ids are not renumbered, and the footer states the run batch."""
    source = tmp_path / "spectra"
    source.mkdir()
    spectra = [
        {
            "id": f"spectrum_{scan}",
            "run_file_name": run,
            "scan": [scan],
            "ms_level": 2,
            "centroid": True,
            "scan_start_time": 1.0,
            "total_ion_current": 10.0,
            "mz": [100.0],
            "intensity": [5.0],
        }
        for scan, run in enumerate(["run_b", "run_a", "run_b"])
    ]
    with MzWriter(source / "rb.mz.parquet") as writer:
        writer.write_batch(spectra)

    _relayout(source, tmp_path / "sorted", "--view", "mz", "--sort-by", "run_batch")

    relayouted = pq.ParquetFile(tmp_path / "sorted" / "rb.mz.parquet")
    assert relayouted.schema_arrow.metadata[b"qpx.sort_order"] == b"run_batch"
    assert sorted(relayouted.read(columns=["id"]).column(0).to_pylist()) == ["spectrum_0", "spectrum_1", "spectrum_2"]


def test_relayout_renumbers_ids_and_the_references_to_them(tmp_path):
    """Sorted views get ids 1, 2, 3, ... and every column holding them follows."""
    _relayout(_linked_dataset(tmp_path / "ds"), tmp_path / "sorted")

    pg = pq.read_table(tmp_path / "sorted" / "ds.pg.parquet")
    feature = pq.read_table(tmp_path / "sorted" / "ds.feature.parquet")
    psm = pq.read_table(tmp_path / "sorted" / "ds.psm.parquet")
    assert pg.select(["anchor_protein", "pg_id"]).to_pylist() == [
        {"anchor_protein": anchor, "pg_id": number} for number, anchor in enumerate(["P1", "P2", "P3"], start=1)
    ]
    assert feature.select(["peptidoform", "feature_id", "pg_ids", "psm_ids"]).to_pylist() == [
        {"peptidoform": peptide, "feature_id": number, "pg_ids": [number], "psm_ids": [number]}
        for number, peptide in enumerate(["AAAK", "BBBK", "CCCK"], start=1)
    ]
    # A reference to a feature the view lacks keeps its value.
    assert psm.select(["peptidoform", "psm_id", "feature_id"]).to_pylist() == [
        {"peptidoform": peptide, "psm_id": number, "feature_id": feature_id}
        for number, (peptide, feature_id) in enumerate(
            [("AAAK", 1), ("BBBK", 2), ("CCCK", 3), ("DDDK", 12345), ("EEEK", None)], start=1
        )
    ]
    for table in (pg, feature, psm):
        assert table.schema.metadata[b"identity_source"] == b"provided"
    # feature was written again for psm_ids after psm was sorted, and still states its order.
    feature_file = pq.ParquetFile(tmp_path / "sorted" / "ds.feature.parquet")
    sorting = feature_file.metadata.row_group(0).sorting_columns
    assert [feature_file.schema.column(column.column_index).path for column in sorting] == [
        "anchor_protein",
        "peptidoform",
        "charge",
        "run_file_name",
    ]


def test_relayout_of_one_view_rewrites_the_references_in_the_others(tmp_path):
    """psm keeps its order and ids when only feature is sorted, and follows the new feature ids."""
    source = _linked_dataset(tmp_path / "ds")
    before = pq.read_table(source / "ds.psm.parquet")

    _relayout(source, tmp_path / "sorted", "--view", "feature")

    psm = pq.read_table(tmp_path / "sorted" / "ds.psm.parquet")
    feature = pq.read_table(tmp_path / "sorted" / "ds.feature.parquet").to_pylist()
    new_ids = {row["peptidoform"]: row["feature_id"] for row in feature}
    assert psm.column("psm_id").equals(before.column("psm_id"))
    assert psm.column("feature_id").to_pylist() == [
        new_ids.get(peptide, old)
        for peptide, old in zip(before.column("peptidoform").to_pylist(), before.column("feature_id").to_pylist())
    ]
    assert [row["psm_ids"] for row in feature] == [
        [row["psm_id"]] for row in sorted(before.to_pylist()[:3], key=lambda row: row["peptidoform"])
    ]


def test_relayout_rewrites_the_feature_ids_of_the_traces(tmp_path):
    """xic.feature_ids and feature_scores[].feature_id follow the renumbered features."""
    source = _linked_dataset(tmp_path / "ds")
    old_ids = {row["peptidoform"]: row["feature_id"] for row in pq.read_table(source / "ds.feature.parquet").to_pylist()}
    with XicWriter(source / "ds.xic.parquet") as writer:
        writer.write_batch(
            [make_xic_record(old_ids[peptide], peptidoform=peptide) for peptide in ("CCCK", "AAAK")]
            + [make_xic_record(12345, peptidoform="DDDK")]
        )

    _relayout(source, tmp_path / "sorted")

    traces = pq.read_table(tmp_path / "sorted" / "ds.xic.parquet").to_pylist()
    # A reference to a feature the view lacks keeps its value.
    expected = {"AAAK": [1], "CCCK": [3], "DDDK": [12345]}
    assert {row["peptidoform"]: row["feature_ids"] for row in traces} == expected
    assert {row["peptidoform"]: [score["feature_id"] for score in row["feature_scores"]] for row in traces} == expected


def test_relayout_points_fragments_at_their_renumbered_features(tmp_path):
    """fragment rows, keyed by feature_id and having no id of their own, follow the renumbered features."""
    source = _linked_dataset(tmp_path / "ds")
    old_ids = {row["peptidoform"]: row["feature_id"] for row in pq.read_table(source / "ds.feature.parquet").to_pylist()}
    with FragmentWriter(source / "ds.fragment.parquet") as writer:
        writer.write_batch(
            [
                {
                    "feature_id": old_ids[peptide],
                    "run_file_name": "run_01",
                    "peptidoform": peptide,
                    "charge": 2,
                    "label": "LFQ",
                    "fragment_index": 1,
                    "ion_type": "y3",
                    "fragment_charge": 1,
                }
                for peptide in ("CCCK", "AAAK")
            ]
        )
    _relayout(source, tmp_path / "sorted")

    fragment = pq.read_table(tmp_path / "sorted" / "ds.fragment.parquet")
    assert fragment.column("feature_id").to_pylist() == [3, 1]
    assert b"identity_source" not in pq.read_metadata(tmp_path / "sorted" / "ds.fragment.parquet").metadata
    with Dataset(str(tmp_path / "sorted")) as dataset:
        result = dataset.validate(["feature", "fragment"], strict=True, check_identity=True)["fragment"]
    assert result.is_valid, result.issues


def test_relayout_sorts_the_traces_and_rounds_their_measurements(tmp_path):
    """xic is sorted by peptidoform, charge, transition, run and label; intensities keep 12 bits, times 16."""
    source = _linked_dataset(tmp_path / "ds")
    raw = [100.123456, 200.654321, 150.0]
    with XicWriter(source / "ds.xic.parquet") as writer:
        writer.write_batch(
            [
                {**make_xic_record(1, peptidoform=peptide, run_file_name=run), "intensity": raw}
                for peptide, run in (("CCCK", "run_02"), ("AAAK", "run_02"), ("CCCK", "run_01"), ("AAAK", "run_01"))
            ]
        )

    _relayout(source, tmp_path / "sorted")

    table = pq.read_table(tmp_path / "sorted" / "ds.xic.parquet")
    order = [(row["peptidoform"], row["run_file_name"]) for row in table.to_pylist()]
    assert order == [("AAAK", "run_01"), ("AAAK", "run_02"), ("CCCK", "run_01"), ("CCCK", "run_02")]
    assert table.schema.metadata[b"qpx.sort_order"] == b"peptidoform,charge,transition,run_file_name,label"
    plan = json.loads(table.schema.metadata[b"qpx.mantissa_bits"])
    assert (plan["intensity"], plan["rt"]) == (12, 16)
    rounded = round_table(pq.read_table(source / "ds.xic.parquet"), plan).column("intensity").to_pylist()
    assert table.column("intensity").to_pylist() == rounded
    assert rounded[0] != pq.read_table(source / "ds.xic.parquet").column("intensity").to_pylist()[0]


def test_relayout_asks_for_the_order_of_a_view_without_a_default(tmp_path):
    source = _linked_dataset(tmp_path / "ds")
    target = tmp_path / "sorted"

    result = CliRunner().invoke(
        qpx_main, ["transform", "relayout", "--dataset", str(source), "--output-folder", str(target), "--view", "fragment"]
    )

    assert result.exit_code != 0
    assert "fragment has no default sort order" in result.output
    assert not target.exists()


def _psm_table(writer, first, count):
    records = [make_psm_record(scan=[scan]) for scan in range(first, first + count)]
    return writer.align_table_to_schema(pa.Table.from_pylist(records, schema=writer.arrow_schema))


def _row_groups_and_scans(path):
    parquet = pq.ParquetFile(path)
    groups = [parquet.metadata.row_group(i).num_rows for i in range(parquet.metadata.num_row_groups)]
    return groups, [scan for (scan,) in parquet.read(columns=["scan"]).column("scan").to_pylist()]


def _write_psm_tables(path, sizes):
    with PsmWriter(path) as writer:
        first = 1
        for count in sizes:
            writer.write_table(_psm_table(writer, first, count))
            first += count
    return _row_groups_and_scans(path)


def test_consecutive_tables_share_a_row_group(tmp_path):
    """A writer fills a row group before it starts the next, also across write_table() calls (#377)."""
    groups, scans = _write_psm_tables(tmp_path / "ds.psm.parquet", [4, 1294])
    assert groups == [1298]
    assert scans == list(range(1, 1299))


def test_tables_larger_than_a_row_group_leave_only_the_last_group_short(tmp_path, monkeypatch):
    """Each table completes the group the tables before it left open."""
    monkeypatch.setattr(encoding, "ROW_GROUP_ROWS", 100)
    groups, scans = _write_psm_tables(tmp_path / "ds.psm.parquet", [150, 150, 150])
    assert groups == [100, 100, 100, 100, 50]
    assert scans == list(range(1, 451))


def test_tables_sharing_a_row_group_keep_to_its_byte_cap(tmp_path, monkeypatch):
    """The byte cap counts the rows of every table in the group."""
    with PsmWriter(tmp_path / "probe.psm.parquet") as writer:
        monkeypatch.setattr(encoding, "ROW_GROUP_BYTES", writer.identified_table(_psm_table(writer, 1, 20)).nbytes)
    groups, _ = _write_psm_tables(tmp_path / "ds.psm.parquet", [15, 15, 15, 15])
    assert sum(groups) == 60
    assert all(15 < rows < 30 for rows in groups[:-1])


def test_tables_and_flushed_batches_share_row_groups_in_call_order(tmp_path):
    """A flushed batch fills the row group of the tables written before it, and the next table continues it."""
    path = tmp_path / "ds.psm.parquet"
    with PsmWriter(path, batch_size=1) as writer:
        writer.write_table(_psm_table(writer, 1, 2))
        writer.write_batch([make_psm_record(scan=[3])])
        writer.write_table(_psm_table(writer, 4, 2))
    assert _row_groups_and_scans(path) == ([5], [1, 2, 3, 4, 5])


def test_flushed_batches_fill_row_groups(tmp_path, monkeypatch):
    """Batches smaller than a row group are not each a group of their own (#377)."""
    monkeypatch.setattr(encoding, "ROW_GROUP_ROWS", 4)
    path = tmp_path / "ds.psm.parquet"
    with PsmWriter(path, batch_size=3) as writer:
        writer.write_batch([make_psm_record(scan=[scan]) for scan in range(1, 11)])
    assert _row_groups_and_scans(path) == ([4, 4, 2], list(range(1, 11)))


def test_footer_keys_set_after_a_table_reach_the_file(tmp_path):
    """Keys set before close are in the footer although the table has not reached the file yet."""
    path = tmp_path / "ds.psm.parquet"
    with PsmWriter(path) as writer:
        writer.write_table(_psm_table(writer, 1, 2))
        writer.set_scan_format("index")
        writer.add_footer_metadata({b"x_test": b"1"})
    parquet = pq.ParquetFile(path)
    assert parquet.metadata.metadata[b"scan_format"] == b"index"
    assert parquet.metadata.metadata[b"x_test"] == b"1"
    assert parquet.schema_arrow.metadata[b"scan_format"] == b"index"


def test_an_empty_table_publishes_an_empty_file(tmp_path):
    """Writing an empty table still publishes the view."""
    path = tmp_path / "ds.psm.parquet"
    with PsmWriter(path) as writer:
        writer.write_table(_psm_table(writer, 1, 0))
    assert pq.read_metadata(path).num_rows == 0
    assert pq.read_metadata(path).metadata[b"file_type"] == b"psm_file"


def test_a_failed_body_does_not_publish_the_tables_it_wrote(tmp_path):
    """Tables written before an error in the body never reach the destination."""
    path = tmp_path / "ds.psm.parquet"
    with pytest.raises(RuntimeError, match="body failure"):
        with PsmWriter(path) as writer:
            writer.write_table(_psm_table(writer, 1, 2))
            raise RuntimeError("body failure")
    assert not list(tmp_path.iterdir())


def _row_groups(path):
    metadata = pq.read_metadata(path)
    return [metadata.row_group(i).num_rows for i in range(metadata.num_row_groups)]


def test_sampled_writer_fills_row_groups_across_tables(tmp_path, monkeypatch):
    """A rewrite that writes one table per batch or source row group leaves only its last group short (#377)."""
    monkeypatch.setattr(encoding, "ROW_GROUP_ROWS", 300)
    table = pa.table({"x": pa.array(range(2004), pa.int64())})
    path = tmp_path / "out.parquet"
    with SampledParquetWriter(path, table.schema, "zstd") as writer:
        for offset, count in ((0, 1000), (1000, 1000), (2000, 4)):
            writer.write_table(table.slice(offset, count))
    assert _row_groups(path) == [300] * 6 + [204]
    assert pq.read_table(path).equals(table)


def test_sampled_writer_writes_queued_rows_before_a_sized_table(tmp_path):
    """A table written with its own row-group size follows the rows queued before it."""
    table = pa.table({"x": pa.array(range(10), pa.int64())})
    path = tmp_path / "out.parquet"
    with SampledParquetWriter(path, table.schema, "zstd") as writer:
        writer.write_table(table.slice(0, 3))
        writer.write_table(table.slice(3), row_group_size=7)
    assert _row_groups(path) == [3, 7]
    assert pq.read_table(path).equals(table)


def test_a_rewritten_view_fills_row_groups_across_source_row_groups(tmp_path, monkeypatch):
    """normalize-accessions and protein-properties wrote one group per batch, leaving 4-row groups (#377)."""
    from qpx.transforms.protein_properties import _rewrite_view

    monkeypatch.setattr(encoding, "ROW_GROUP_ROWS", 300)
    table = pa.table({"x": pa.array(range(2004), pa.int64())})
    source, destination = tmp_path / "in.parquet", tmp_path / "out.parquet"
    with pq.ParquetWriter(source, table.schema) as writer:
        for offset, count in ((0, 1000), (1000, 1000), (2000, 4)):
            writer.write_table(table.slice(offset, count))
    _rewrite_view(source, destination, lambda batch: batch)
    assert _row_groups(destination) == [300] * 6 + [204]
    assert pq.read_table(destination).select(["x"]).equals(table)
