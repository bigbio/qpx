"""Exercise the MSNet conversion script on its producer input layout."""

import csv
import shutil
import subprocess
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.validate import validate_cmd
from scripts import convert_msnet

_SCRIPT = Path(convert_msnet.__file__).resolve()


def _project(root, name, *, run="Sample_A", mz=464.7347, labels=("label free sample",), scans=(11,), organism="Homo sapiens"):
    path = root / name
    (path / "sdrf").mkdir(parents=True)
    (path / "psm").mkdir()
    (path / "sdrf" / "samples.sdrf.tsv").write_text(
        "source name\tcharacteristics[organism]\tcharacteristics[organism part]\tcomment[data file]\tcomment[label]\n"
        + "".join(f"{name}_{i}\t{organism}\tliver\t{run}.raw\t{label}\n" for i, label in enumerate(labels)),
        encoding="utf-8",
    )
    pq.write_table(
        pa.table(
            {
                "sequence": ["PEPTIDEK"] * len(scans),
                "peptidoform": ["PEPTIDEK"] * len(scans),
                "precursor_charge": [2] * len(scans),
                "posterior_error_probability": [0.0001] * len(scans),
                "retention_time": [60.0] * len(scans),
                "reference_file_name": [run] * len(scans),
                "cal_mass_to_charge": [464.7347] * len(scans),
                "exp_mass_to_charge": [mz] * len(scans),
                "scan": list(scans),
                "modifications": [None] * len(scans),
                "cv_params": [{"Instrument": "LTQ"}] * len(scans),
                "global_qvalue": [0.001] * len(scans),
                "consensus_support": [1.0] * len(scans),
                "mz_array": pa.array([[120.0]] * len(scans), type=pa.list_(pa.float32())),
                "intensity_array": pa.array([[530.0]] * len(scans), type=pa.list_(pa.float32())),
                "ion_type_array": [["y1"]] * len(scans),
                "charge_array": pa.array([[1]] * len(scans), type=pa.list_(pa.int32())),
            },
        ),
        path / "psm" / "input.parquet",
    )
    return path


def _arguments(tmp_path, *projects):
    return ["--input", str(tmp_path / "msnet"), "--output", str(tmp_path / "qpx"), "--projects", *projects]


def _convert(tmp_path, *projects):
    return subprocess.run(
        [sys.executable, str(_SCRIPT), *_arguments(tmp_path, *projects)], capture_output=True, text=True, check=False
    )


def _qc_report(output):
    with (output / "msnet.qc_report.tsv").open() as report:
        return {row["project"]: row for row in csv.DictReader(report, delimiter="\t")}


def test_msnet_partitioned_dataset_passes_qpx_validate(tmp_path):
    project = _project(tmp_path / "msnet", "good", scans=("0", "11"))
    first = pq.read_table(project / "psm" / "input.parquet").slice(0, 1)
    pq.write_table(
        first.set_column(first.schema.get_field_index("scan"), "scan", pa.array(["12"])), project / "psm" / "next.parquet"
    )
    result = _convert(tmp_path, "good")
    assert result.returncode == 0, result.stderr

    output = tmp_path / "qpx"
    validation = CliRunner().invoke(validate_cmd, ["--dataset", str(output), "--max-cpus", "1"])
    assert validation.exit_code == 0, validation.output
    assert "VALID" in validation.output
    files = sorted((output / "psm" / "organism=homo_sapiens" / "run_file_name=Sample_A").glob("*.parquet"))
    rows = [row for file in files for row in pq.ParquetFile(file).read(columns=["psm_id", "scan"]).to_pylist()]
    assert sorted(row["scan"] for row in rows) == [[0], [11], [12]]
    assert len({row["psm_id"] for row in rows}) == 3


def test_msnet_only_publishes_the_projects_that_pass_qc(tmp_path):
    _project(tmp_path / "msnet", "good")
    _project(tmp_path / "msnet", "bad", run="Sample_B", mz=478.8)
    _project(tmp_path / "msnet", "other", run="Sample_C")
    result = _convert(tmp_path, "good", "bad", "other")
    assert "2 converted, 1 QC-skipped, 0 failed" in result.stderr
    output = tmp_path / "qpx"
    assert {f.parent.name for f in (output / "psm").rglob("*.parquet")} == {"run_file_name=Sample_A", "run_file_name=Sample_C"}
    assert pq.read_table(output / "msnet.dataset.parquet")["project_accession"].to_pylist() == ["good;other"]
    assert pq.read_table(output / "msnet.sample.parquet")["sample_accession"].to_pylist() == ["good_0", "other_0"]
    assert pq.read_table(output / "msnet.run.parquet")["run_file_name"].to_pylist() == ["Sample_A", "Sample_C"]
    assert not list(output.glob(".msnet-*"))
    report = _qc_report(output)
    assert report["good"]["status"] == "passed"
    assert report["bad"]["status"] == "qc_failed"
    assert report["bad"]["outlier_count"] == "1"
    validation = CliRunner().invoke(validate_cmd, ["--dataset", str(output), "--max-cpus", "1"])
    assert validation.exit_code == 0, validation.output


def test_msnet_qc_query_error_fails_the_project(tmp_path, monkeypatch):
    _project(tmp_path / "msnet", "good")
    monkeypatch.setattr(sys, "argv", [str(_SCRIPT), *_arguments(tmp_path, "good")])
    sql_build = convert_msnet.sql_build
    monkeypatch.setattr(convert_msnet, "sql_build", lambda sql, *, path: sql_build(sql, path=f"{path}/missing"))

    assert convert_msnet.main() == 1
    output = tmp_path / "qpx"
    assert not list(output.rglob("*.parquet"))
    report = _qc_report(output)["good"]
    assert report["status"] == "qc_error"
    assert report["total_psms"] == ""


def test_msnet_missing_project_exits_nonzero(tmp_path):
    result = _convert(tmp_path, "missing")
    assert result.returncode != 0
    assert "Project directory not found" in result.stderr
    assert "1 failed" in result.stderr


@pytest.mark.parametrize("labels", [("TMT128N", "TMT129C"), ("NT=TMT128N", "NT=TMT129C")])
def test_msnet_rejects_labelled_sdrf_at_input(tmp_path, labels):
    project = _project(tmp_path / "msnet", "labelled", labels=labels)
    (project / "psm" / "input.parquet").write_text("This file must not be read.", encoding="utf-8")
    result = _convert(tmp_path, "labelled")
    assert result.returncode != 0
    assert "MSNet only supports label-free SDRF" in result.stderr
    assert "TMT128N" in result.stderr
    assert not list((tmp_path / "qpx").rglob("*.parquet"))


def test_msnet_rejects_a_raw_file_name_shared_by_two_projects(tmp_path):
    _project(tmp_path / "msnet", "first")
    _project(tmp_path / "msnet", "second", organism="Mus musculus")
    result = _convert(tmp_path, "first", "second")
    assert result.returncode != 0
    assert "run_file_name collision" in result.stderr
    assert all(value in result.stderr for value in ("first", "second", "Sample_A"))
    output = tmp_path / "qpx"
    assert len(list((output / "psm").rglob("*.parquet"))) <= 1


def test_msnet_reports_rows_without_a_valid_scan(tmp_path):
    _project(tmp_path / "msnet", "bad", scans=("11", "not a scan", None))
    result = _convert(tmp_path, "bad")
    assert result.returncode != 0
    assert "2 invalid scan values" in result.stderr
    assert "input.parquet" in result.stderr
    assert "2 rows without a scan number, from row 2" in result.stderr
    assert not list((tmp_path / "qpx").rglob("*.parquet"))


@pytest.mark.parametrize("existing", ["psm", "metadata"])
def test_msnet_refuses_to_reuse_an_output_with_parquet_files(tmp_path, existing):
    project = _project(tmp_path / "msnet", "good")
    first = _convert(tmp_path, "good")
    assert first.returncode == 0, first.stderr
    output = tmp_path / "qpx"
    if existing == "psm":
        for path in output.glob("msnet.*.parquet"):
            path.unlink()
    else:
        shutil.rmtree(output / "psm")
        path = project / "psm" / "input.parquet"
        table = pq.read_table(path)
        pq.write_table(
            table.set_column(table.schema.get_field_index("exp_mass_to_charge"), "exp_mass_to_charge", pa.array([478.8])), path
        )
    before = {path: path.read_bytes() for path in output.rglob("*") if path.is_file()}

    result = _convert(tmp_path, "good")

    assert result.returncode != 0
    assert "already contains MSNet output" in result.stderr
    assert "Converting" not in result.stderr
    assert {path: path.read_bytes() for path in output.rglob("*") if path.is_file()} == before


def test_msnet_rejects_tmt_under_a_mixed_case_sdrf_header(tmp_path):
    project = _project(tmp_path / "msnet", "labelled", labels=("TMT126", "TMT127N"))
    sdrf = project / "sdrf" / "samples.sdrf.tsv"
    sdrf.write_text(sdrf.read_text().replace("comment[label]", "Comment[Label]"))

    result = _convert(tmp_path, "labelled")

    assert result.returncode != 0
    assert "MSNet only supports label-free SDRF" in result.stderr
    assert not list((tmp_path / "qpx").rglob("*.parquet"))


@pytest.mark.parametrize("second", ["comment[label]", "Comment[Label]"])
def test_msnet_reads_the_last_value_of_a_repeated_label_header(tmp_path, second):
    project = _project(tmp_path / "msnet", "labelled")
    sdrf = project / "sdrf" / "samples.sdrf.tsv"
    header, row = sdrf.read_text().splitlines()
    sdrf.write_text(f"{header}\t{second}\n{row}\tTMT126\n")

    result = _convert(tmp_path, "labelled")

    assert result.returncode != 0
    assert "MSNet only supports label-free SDRF" in result.stderr


def test_msnet_reads_the_legacy_sdrf_datafile_header(tmp_path):
    project = _project(tmp_path / "msnet", "good")
    sdrf = project / "sdrf" / "samples.sdrf.tsv"
    header, row = sdrf.read_text().splitlines()
    modification = "comment[modification parameters]"
    sdrf.write_text(
        header.replace("comment[data file]", "comment[datafile]")
        + f"\t{modification}\t{modification}\n"
        + row
        + "\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\tNT=Oxidation;AC=UNIMOD:35;TA=M;MT=Variable\n"
    )

    result = _convert(tmp_path, "good")

    assert result.returncode == 0, result.stderr
    output = tmp_path / "qpx"
    assert pq.read_table(output / "msnet.sample.parquet")["sample_accession"].to_pylist() == ["good_0"]
    (run,) = pq.read_table(output / "msnet.run.parquet").to_pylist()
    assert run["run_file_name"] == "Sample_A"
    assert run["samples"][0]["sample_accession"] == "good_0"
    assert [mod["accession"] for mod in run["modification_parameters"]] == ["UNIMOD:4", "UNIMOD:35"]


@pytest.mark.parametrize("second", ["characteristics[organism part]", "Characteristics[Organism Part]"])
def test_msnet_joins_the_values_of_a_repeated_characteristics_column(tmp_path, second):
    """Two organism part columns, as in the PXD019909 SDRF, give 'liver; hepatocyte' as convert sdrf does, in any case."""
    project = _project(tmp_path / "msnet", "good")
    sdrf = project / "sdrf" / "samples.sdrf.tsv"
    header, row = sdrf.read_text().splitlines()
    sdrf.write_text(f"{header}\t{second}\n{row}\thepatocyte\n")

    result = _convert(tmp_path, "good")

    assert result.returncode == 0, result.stderr
    assert pq.read_table(tmp_path / "qpx" / "msnet.sample.parquet")["organism_part"].to_pylist() == ["liver; hepatocyte"]


def test_msnet_requires_a_data_file_in_every_sdrf_row(tmp_path):
    project = _project(tmp_path / "msnet", "bad")
    sdrf = project / "sdrf" / "samples.sdrf.tsv"
    sdrf.write_text(sdrf.read_text().replace("Sample_A.raw", ""))

    result = _convert(tmp_path, "bad")

    assert result.returncode != 0
    assert "SDRF column 'comment[data file]' contains missing or blank" in result.stderr
    assert not list((tmp_path / "qpx").rglob("*.parquet"))


def test_msnet_rejects_a_sample_accession_shared_by_two_projects(tmp_path):
    _project(tmp_path / "msnet", "first")
    project = _project(tmp_path / "msnet", "second", run="Sample_B", organism="Mus musculus")
    sdrf = project / "sdrf" / "samples.sdrf.tsv"
    sdrf.write_text(sdrf.read_text().replace("second_0", "first_0"))

    result = _convert(tmp_path, "first", "second")

    assert result.returncode != 0
    assert "FAILED second: sample_accession collision: first_0 (also in first)" in result.stderr
    output = tmp_path / "qpx"
    assert {f.parent.name for f in (output / "psm").rglob("*.parquet")} == {"run_file_name=Sample_A"}
    assert pq.read_table(output / "msnet.run.parquet")["run_file_name"].to_pylist() == ["Sample_A"]
    assert pq.read_table(output / "msnet.dataset.parquet")["project_accession"].to_pylist() == ["first"]


@pytest.mark.parametrize("missing", [None, float("nan")], ids=["null", "nan"])
@pytest.mark.parametrize("evaluated", [0, 1])
def test_msnet_qc_only_counts_psms_with_a_mass_error(tmp_path, evaluated, missing):
    _project(tmp_path / "msnet", "good")
    project = _project(tmp_path / "msnet", "bad", run="Sample_B", scans=(1, 2, 3, 4, 5), mz=478.8)
    path = project / "psm" / "input.parquet"
    table = pq.read_table(path)
    column = "cal_mass_to_charge"
    masses = pa.array([464.7347] * evaluated + [missing] * (5 - evaluated), type=table[column].type)
    pq.write_table(table.set_column(table.schema.get_field_index(column), column, masses), path)

    result = _convert(tmp_path, "good", "bad")

    if evaluated:
        assert result.returncode == 0, result.stderr
        assert "1 converted, 1 QC-skipped, 0 failed" in result.stderr
    else:
        assert result.returncode == 1, result.stderr
        assert "1 converted, 0 QC-skipped, 1 failed" in result.stderr
    output = tmp_path / "qpx"
    report = _qc_report(output)["bad"]
    assert report["status"] == ("qc_failed" if evaluated else "qc_error")
    assert report["total_psms"] == "5"
    assert report["evaluated_psms"] == str(evaluated)
    assert report["outlier_pct"] == ("100.0" if evaluated else "")
    assert {f.parent.name for f in (output / "psm").rglob("*.parquet")} == {"run_file_name=Sample_A"}
    validation = CliRunner().invoke(validate_cmd, ["--dataset", str(output), "--max-cpus", "1"])
    assert validation.exit_code == 0, validation.output


@pytest.mark.parametrize("reference", ["Sample_A.raw", "Not_in_SDRF.raw"])
def test_msnet_matches_psm_runs_to_the_sdrf(tmp_path, reference):
    project = _project(tmp_path / "msnet", "good")
    path = project / "psm" / "input.parquet"
    table = pq.read_table(path)
    column = "reference_file_name"
    pq.write_table(table.set_column(table.schema.get_field_index(column), column, pa.array([reference])), path)

    result = _convert(tmp_path, "good")

    output = tmp_path / "qpx"
    if reference == "Not_in_SDRF.raw":
        assert result.returncode == 1, result.stderr
        assert "PSM run_file_name values absent from SDRF: Not_in_SDRF" in result.stderr
        assert not list(output.rglob("*.parquet"))
    else:
        assert result.returncode == 0, result.stderr
        assert {f.parent.name for f in (output / "psm").rglob("*.parquet")} == {"run_file_name=Sample_A"}
        validation = CliRunner().invoke(validate_cmd, ["--dataset", str(output), "--max-cpus", "1"])
        assert validation.exit_code == 0, validation.output


@pytest.mark.parametrize("scan", [None, 11.9, 11.0])
def test_msnet_rejects_missing_or_float_scan_columns(tmp_path, scan):
    _project(tmp_path / "msnet", "good")
    project = _project(tmp_path / "msnet", "bad", run="Sample_B", scans=(scan,))
    path = project / "psm" / "input.parquet"
    if scan is None:
        pq.write_table(pq.read_table(path).drop_columns(["scan"]), path)

    result = _convert(tmp_path, "good", "bad")

    assert result.returncode == 1, result.stderr
    assert "input.parquet:" in result.stderr
    message = "Missing required scan column" if scan is None else "scan column must contain integers or digit strings"
    assert message in result.stderr
    assert "1 converted, 0 QC-skipped, 1 failed" in result.stderr
    output = tmp_path / "qpx"
    assert {f.parent.name for f in (output / "psm").rglob("*.parquet")} == {"run_file_name=Sample_A"}
    validation = CliRunner().invoke(validate_cmd, ["--dataset", str(output), "--max-cpus", "1"])
    assert validation.exit_code == 0, validation.output
