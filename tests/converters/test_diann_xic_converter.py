"""Tests for the DIA-NN XIC -> QPX xic converter."""

from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.convert.diann import convert_diann_cmd, convert_diann_xic_cmd
from qpx.converters.diann.xic_adapter import convert_diann_xic
from qpx.core.data import XicSchema

_DIANN_XIC_SCHEMA = pa.schema(
    [
        pa.field("pr", pa.string(), nullable=False),
        pa.field("feature", pa.string(), nullable=False),
        pa.field("info", pa.int32(), nullable=False),
        pa.field("rt", pa.float32(), nullable=False),
        pa.field("value", pa.float32(), nullable=False),
    ]
)


def _write_xic(path: Path, values: tuple[float, ...] = (10.0, 5.0, 9.0, 7.0)):
    rows = [
        {"pr": "PEPTIDEK2", "feature": "ms1", "info": 0, "rt": 1.0, "value": values[0]},
        {"pr": "PEPTIDEK2", "feature": "y7^1", "info": 0, "rt": 1.0, "value": values[1]},
        {"pr": "PEPTIDEK2", "feature": "y7^1", "info": 0, "rt": 1.1, "value": values[2]},
        {"pr": "PEPTIDEK2", "feature": "y9^1-H2O", "info": 0, "rt": 1.2, "value": values[3]},
        {"pr": "PEPTM(UniMod:35)IDEK3", "feature": "b4^2", "info": 0, "rt": 2.0, "value": values[3]},
        # DIA-NN internal chunk index: not a measurement.
        {"pr": "PEPTIDEK2", "feature": "index", "info": 0, "rt": 0.0, "value": 0.0},
    ]
    pq.write_table(pa.Table.from_pylist(rows, schema=_DIANN_XIC_SCHEMA), path)


def test_convert_diann_xic_merges_runs_and_annotates_transitions(tmp_path):
    first = tmp_path / "run1.xic.parquet"
    second = tmp_path / "run2.xic.parquet"
    _write_xic(first)
    _write_xic(second, values=(1.0, 2.0, 3.0, 4.0))

    output = tmp_path / "dataset.xic.parquet"
    traces = convert_diann_xic([first, second], output)
    assert traces == 8

    table = pq.read_table(output)
    assert XicSchema.validate_full(table, strict=True).issues == []
    assert set(table.column("run_file_name").to_pylist()) == {"run1", "run2"}
    assert "index" not in set(table.column("transition").to_pylist())
    metadata = pq.read_schema(output).metadata
    assert metadata[b"xic_selection"] == b"targets"
    assert metadata[b"xic_window"] == b"apex"
    assert metadata[b"xic_rt_unit"] == b"seconds"
    assert metadata[b"transition_format"] == b"mzPAF"

    by_id = {row["xic_id"]: row for row in table.to_pylist()}
    ms1 = by_id["run1|PEPTIDEK2|ms1"]
    assert ms1["transition_type"] == "ms1"
    assert ms1["peptidoform"] == "PEPTIDEK"
    assert ms1["charge"] == 2
    assert ms1["isotope"] == 0
    assert ms1["feature_ids"] is None
    assert ms1["feature_scores"] is None
    assert ms1["target_mz"] is None
    assert ms1["rt"] == [60.0]
    assert ms1["intensity"] == [10.0]

    fragment = by_id["run1|PEPTIDEK2|y7^1"]
    assert fragment["transition_type"] == "fragment"
    assert fragment["fragment_type"] == "y"
    assert fragment["fragment_number"] == 7
    assert fragment["fragment_charge"] == 1
    assert fragment["rt"] == pytest.approx([60.0, 66.0], rel=1e-6)
    assert fragment["intensity"] == pytest.approx([5.0, 9.0])

    modified = by_id["run1|PEPTM(UniMod:35)IDEK3|b4^2"]
    assert modified["peptidoform"] == "PEPTM[UNIMOD:35]IDEK"
    assert modified["charge"] == 3
    assert modified["fragment_type"] == "b"
    assert modified["fragment_number"] == 4
    assert modified["fragment_charge"] == 2

    loss = by_id["run1|PEPTIDEK2|y9-H2O^1"]
    assert loss["transition"] == "y9-H2O^1"
    assert loss["neutral_loss"] == "-H2O"
    assert loss["fragment_charge"] == 1


def test_convert_diann_xic_rejects_missing_columns(tmp_path):
    path = tmp_path / "broken.xic.parquet"
    pq.write_table(pa.table({"pr": ["PEPTIDEK2"]}), path)

    with pytest.raises(ValueError, match="missing DIA-NN XIC column"):
        convert_diann_xic([path], tmp_path / "out.xic.parquet")


def test_diann_xic_cli(tmp_path):
    xic_folder = tmp_path / "xic"
    xic_folder.mkdir()
    _write_xic(xic_folder / "run1.xic.parquet")

    output = tmp_path / "out"
    result = CliRunner().invoke(
        convert_diann_xic_cmd,
        ["--xic-folder", str(xic_folder), "--output-folder", str(output), "--output-prefix", "PXD000001"],
    )
    assert result.exit_code == 0, result.output
    assert "4 traces" in result.output
    assert (output / "PXD000001.xic.parquet").exists()


def test_diann_xic_cli_does_not_replace_the_export_of_a_run(tmp_path):
    """In one folder, the export of run1 and the xic view of a dataset run1 are the same file."""
    export = tmp_path / "run1.xic.parquet"
    _write_xic(export)
    before = export.read_bytes()
    arguments = ["--xic-folder", str(tmp_path), "--output-folder", str(tmp_path), "--output-prefix"]
    result = CliRunner().invoke(convert_diann_xic_cmd, [*arguments, "run1"])
    assert result.exit_code == 1
    assert "would replace run1.xic.parquet, which it reads" in result.output
    assert export.read_bytes() == before
    assert CliRunner().invoke(convert_diann_xic_cmd, [*arguments, "x"]).exit_code == 0


def test_diann_xic_cli_adds_the_xic_rows_to_the_ontology_of_a_dataset(tmp_path):
    """Written beside the ontology view of a dataset, the xic view gets its rows; the other rows stay."""
    from qpx.writers.ontology import OntologyWriter

    xic_folder = tmp_path / "xic"
    xic_folder.mkdir()
    _write_xic(xic_folder / "run1.xic.parquet")
    output = tmp_path / "out"
    output.mkdir()
    row = {"field_name": "charge", "view": "feature", "ontology_name": "charge state", "ontology_accession": "MS:1000041"}
    with OntologyWriter(output / "PXD000001.ontology.parquet", creator="qpx") as writer:
        writer.write_batch([row])

    result = CliRunner().invoke(
        convert_diann_xic_cmd,
        ["--xic-folder", str(xic_folder), "--output-folder", str(output), "--output-prefix", "PXD000001"],
    )
    assert result.exit_code == 0, result.output
    rows = pq.read_table(output / "PXD000001.ontology.parquet").to_pylist()
    terms = {(entry["view"], entry["field_name"]): entry["ontology_accession"] for entry in rows}
    assert terms[("feature", "charge")] == "MS:1000041"
    assert terms[("xic", "rt")] == "MS:1000595"


def test_diann_xic_cli_joins_the_dataset_of_convert_diann(tmp_path):
    """Without --output-prefix both commands write the diann dataset, and the xic step joins its provenance once."""
    from qpx.dataset import Dataset

    examples = Path(__file__).resolve().parents[1] / "examples" / "diann" / "small"
    xic_folder = tmp_path / "xic"
    xic_folder.mkdir()
    # Named after a run of the report, so that the strict validation resolves its run.
    _write_xic(xic_folder / "20180914_QE8_nLC0_BDA_SA_DIA_Keratinocytes_NN002.xic.parquet")
    output = tmp_path / "out"
    result = CliRunner().invoke(
        convert_diann_cmd,
        [
            "--report-path",
            str(examples / "diann_report.tsv"),
            "--sdrf-file",
            str(examples / "PXD019909-DIA.sdrf.tsv"),
            "--output-folder",
            str(output),
            "--compute-integrity",
            "--no-mudata",
        ],
    )
    assert result.exit_code == 0, result.output
    for _ in range(2):
        result = CliRunner().invoke(convert_diann_xic_cmd, ["--xic-folder", str(xic_folder), "--output-folder", str(output)])
        assert result.exit_code == 0, result.output

    assert (output / "diann.xic.parquet").exists()
    steps = pq.read_table(output / "diann.provenance.parquet").to_pylist()
    assert [step["step_name"] for step in steps] == ["precursor_quantification", "diann_to_qpx", "diann_xic_to_qpx"]
    assert "xic" not in steps[1]["output_views"]
    assert steps[2]["output_views"] == ["xic"]
    assert steps[2]["step_order"] == 3
    assert {"key": "xic_folder", "value": "xic"} in steps[2]["parameters"]
    with Dataset(output, file_prefix="diann") as dataset:
        assert all(result.is_valid for result in dataset.validate(strict=True).values())
        counts = dict(dataset.dataset_meta.to_df().iloc[0]["file_row_counts"])
    assert counts["diann.xic.parquet"] == 4


def test_diann_xic_cli_applies_resource_limits(tmp_path, monkeypatch, process_memory):
    """--max-cpus and --max-memory reach the DuckDB connection that reads the XIC exports, which gets a share of the limit."""
    from qpx.converters.diann import xic_adapter
    from qpx.core.engine import _MEMORY_UNITS

    settings = []
    connect = xic_adapter.create_converter_connection

    def spy(**kwargs):
        con = connect(**kwargs)
        settings.append(con.execute("SELECT current_setting('threads'), current_setting('memory_limit')").fetchone())
        return con

    monkeypatch.setattr(xic_adapter, "create_converter_connection", spy)
    xic_folder = tmp_path / "xic"
    xic_folder.mkdir()
    _write_xic(xic_folder / "run1.xic.parquet")

    result = CliRunner().invoke(
        convert_diann_xic_cmd,
        ["--xic-folder", str(xic_folder), "--output-folder", str(tmp_path / "out"), "--max-cpus", "1", "--max-memory", "1GB"],
    )

    assert result.exit_code == 0, result.output
    [(threads, memory_limit)] = settings
    value, unit = memory_limit.split()
    assert threads == 1
    assert float(value) * _MEMORY_UNITS[unit] < 10**9 / 2
