"""Tests for mzML -> mz.parquet conversion (full spectra).

Covers ``SpectraMappingTransform.write_mz_parquet_from_dir``, the directory
entry point used by ``qpxc convert mz``. Mini mzML files are generated with
pyopenms so the tests are self-contained and fast.
"""

import gzip
import random
import shutil

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

pytest.importorskip("pyopenms")


def _make_mini_mzml(
    path,
    specs,
    native_id="controllerType=0 controllerNumber=1 scan={scan}",
    injection_time=None,
    ion_mobility=None,
    tic=None,
    peaks=([100.0, 200.0, 300.0], [10.0, 20.0, 30.0]),
):
    """Write a minimal mzML at *path*.

    *specs* is a list of ``(ms_level, scan, rt_seconds)`` tuples. MS2+ spectra
    get a precursor and every spectrum the ``(mz, intensity)`` *peaks*. Native
    IDs default to the Thermo ``scan=N`` form so scan-number extraction can be
    exercised.
    """
    import pyopenms as oms

    exp = oms.MSExperiment()
    for ms_level, scan, rt in specs:
        spectrum = oms.MSSpectrum()
        spectrum.setMSLevel(ms_level)
        spectrum.setRT(rt)
        spectrum.setNativeID(native_id.format(scan=scan))
        if tic is not None:
            spectrum.setMetaValue("total ion current", tic)
        if ms_level >= 2:
            precursor = oms.Precursor()
            precursor.setMZ(500.0 + scan)
            precursor.setCharge(2)
            spectrum.setPrecursors([precursor])
        spectrum.set_peaks(peaks)
        exp.addSpectrum(spectrum)
    oms.MzMLFile().store(str(path), exp)
    if injection_time is not None:
        # Vendor converters write the ion injection time as a <scan> cvParam.
        cv_param = (
            f'<cvParam cvRef="MS" accession="MS:1000927" name="ion injection time" value="{injection_time}" '
            'unitAccession="UO:0000028" unitName="millisecond" unitCvRef="UO" />'
        )
        path.write_text(path.read_text().replace("<scan>", "<scan>" + cv_param))
    if ion_mobility is not None:
        # timsTOF converters (tdf2mzml) put the precursor's 1/K0 on the selected ion.
        cv_param = (
            f'<cvParam cvRef="MS" accession="MS:1002815" name="inverse reduced ion mobility" value="{ion_mobility}" '
            'unitCvRef="MS" unitAccession="MS:1002814" unitName="volt-second per square centimeter" />'
        )
        path.write_text(path.read_text().replace("<selectedIon>", "<selectedIon>" + cv_param))


@pytest.fixture
def mzml_dir(tmp_path):
    """Directory with one mini mzML: 1 MS1 + 2 MS2 spectra."""
    d = tmp_path / "mzml"
    d.mkdir()
    _make_mini_mzml(d / "run_a.mzML", [(1, 1, 60.0), (2, 2, 60.5), (2, 3, 61.0)])
    return d


def test_from_dir_all_levels(mzml_dir, tmp_path):
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    out = tmp_path / "out.mz.parquet"
    SpectraMappingTransform(mzml_directory=mzml_dir).write_mz_parquet_from_dir(out)

    table = pq.read_table(str(out))
    assert table.num_rows == 3  # 1 MS1 + 2 MS2
    assert {"run_file_name", "scan", "ms_level", "mz", "intensity"} <= set(table.column_names)
    assert set(table.column("run_file_name").to_pylist()) == {"run_a"}
    assert sorted(table.column("scan").to_pylist()) == [[1], [2], [3]]
    # every spectrum keeps its peaks
    assert all(len(mz) == 3 for mz in table.column("mz").to_pylist())


def test_from_dir_ms2_only(mzml_dir, tmp_path):
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    out = tmp_path / "out_ms2.mz.parquet"
    SpectraMappingTransform(mzml_directory=mzml_dir).write_mz_parquet_from_dir(out, ms_levels=[2])

    table = pq.read_table(str(out))
    assert table.num_rows == 2
    assert set(table.column("ms_level").to_pylist()) == {2}
    precursors = table.column("precursors").to_pylist()
    assert all(p and p[0]["selected_ion_mz"] > 0 for p in precursors)


def test_from_dir_reads_gzip(tmp_path):
    """pyopenms reads .mzML.gz directly; run name strips the .gz extension."""
    d = tmp_path / "mzml_gz"
    d.mkdir()
    plain = d / "run_b.mzML"
    _make_mini_mzml(plain, [(2, 10, 60.0)])
    with open(plain, "rb") as fin, gzip.open(str(d / "run_b.mzML.gz"), "wb") as fout:
        shutil.copyfileobj(fin, fout)
    plain.unlink()  # leave only the .gz

    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    out = tmp_path / "out_gz.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    table = pq.read_table(str(out))
    assert table.num_rows == 1
    assert table.column("run_file_name").to_pylist() == ["run_b"]
    assert table.column("scan").to_pylist() == [[10]]


@pytest.mark.parametrize("extension", [".mzML.gz", ".mzml"])
def test_convert_mz_rejects_duplicate_run_names(tmp_path, monkeypatch, extension):
    """Conflicting run names fail before any spectra are read or output is created."""
    from qpx.cli.convert.mz import convert_mz_cmd
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    directory = tmp_path / "mzml"
    directory.mkdir()
    _make_mini_mzml(directory / "run_a.mzML", [(2, 1, 60.0)])
    shutil.copyfile(directory / "run_a.mzML", directory / "run_b.mzML")
    for run in ("run_a", "run_b"):
        plain = directory / f"{run}.mzML"
        duplicate = directory / f"{run}{extension}"
        if extension.endswith(".gz"):
            with plain.open("rb") as source, gzip.open(duplicate, "wb") as target:
                shutil.copyfileobj(source, target)
        else:
            shutil.copyfile(plain, duplicate)
    monkeypatch.setattr(
        SpectraMappingTransform,
        "_write_mzml_spectra",
        lambda *args, **kwargs: pytest.fail("Spectra must not be read before run names are checked"),
    )
    output = tmp_path / "out.mz.parquet"
    result = CliRunner().invoke(convert_mz_cmd, ["--mzml-dir", str(directory), "--output", str(output)])

    assert result.exit_code == 1
    for run in ("run_a", "run_b"):
        assert f"{run}:" in result.output
        assert f"{run}.mzML" in result.output
        assert f"{run}{extension}" in result.output
    assert not output.exists()


def test_from_dir_empty_raises(tmp_path):
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(FileNotFoundError):
        SpectraMappingTransform(mzml_directory=empty).write_mz_parquet_from_dir(tmp_path / "x.mz.parquet")


def test_files_without_a_spectrum_of_the_requested_levels_stop_the_conversion(mzml_dir, tmp_path):
    """No file is written, so an earlier one is not passed off as the conversion's."""
    from qpx.cli.convert.mz import convert_mz_cmd

    out = tmp_path / "x.mz.parquet"
    out.write_bytes(b"earlier")
    result = CliRunner().invoke(convert_mz_cmd, ["--mzml-dir", str(mzml_dir), "--output", str(out), "--ms-levels", "3,4"])
    assert result.exit_code == 1
    assert result.output == f"Error: The mzML files in {mzml_dir} have no spectrum of MS level 3, 4\n"
    assert out.read_bytes() == b"earlier"


@pytest.mark.parametrize(
    ("native_id", "expected"),
    [("index={scan}", [[4]]), ("frame=120 scan={scan}", [[120, 4]])],
)
def test_scan_keeps_native_id_components(tmp_path, native_id, expected):
    """mz.scan follows the PSM/feature convention, including tdf2mzml ``index=N`` IDs."""
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    _make_mini_mzml(d / "run_c.mzML", [(2, 4, 60.0)], native_id=native_id)
    out = tmp_path / "out.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    assert pq.read_table(str(out)).column("scan").to_pylist() == expected


def test_ion_injection_time_comes_from_the_scan_acquisition(tmp_path):
    """The mzML scan's ion injection time (MS:1000927) is kept; a scan without one is null."""
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    _make_mini_mzml(d / "run_d.mzML", [(1, 1, 60.0)], injection_time=55.0)
    _make_mini_mzml(d / "run_e.mzML", [(1, 1, 60.0)])
    out = tmp_path / "out.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    rows = pq.read_table(str(out), columns=["run_file_name", "ion_injection_time"]).to_pylist()
    assert {row["run_file_name"]: row["ion_injection_time"] for row in rows} == {"run_d": 55.0, "run_e": None}


def test_inverse_ion_mobility_comes_from_the_selected_ion(tmp_path):
    """PASEF MS2 spectra keep their 1/K0; spectra without one stay null."""
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    _make_mini_mzml(d / "run_g.mzML", [(2, 1, 60.0)], native_id="index={scan}", ion_mobility=0.88)
    _make_mini_mzml(d / "run_h.mzML", [(2, 1, 60.0)])
    out = tmp_path / "out.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    rows = pq.read_table(str(out), columns=["run_file_name", "inverse_ion_mobility"]).to_pylist()
    mobility = {row["run_file_name"]: row["inverse_ion_mobility"] for row in rows}
    assert mobility["run_g"] == pytest.approx(0.88)
    assert mobility["run_h"] is None


def test_peak_arrays_use_byte_stream_split(tmp_path):
    """Continuous spectrum m/z and intensity leaves measure smallest, and are written, with BYTE_STREAM_SPLIT."""
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    rng = random.Random(0)
    mz = sorted(rng.uniform(100, 2000) for _ in range(2000))
    intensity = [rng.lognormvariate(10, 2) for _ in range(2000)]
    _make_mini_mzml(d / "run_f.mzML", [(1, 1, 60.0), (2, 2, 60.5)], peaks=(mz, intensity))
    out = tmp_path / "out.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    row_group = pq.ParquetFile(str(out)).metadata.row_group(0)
    encodings = {row_group.column(i).path_in_schema: row_group.column(i).encodings for i in range(row_group.num_columns)}
    assert "BYTE_STREAM_SPLIT" in encodings["mz.list.element"]
    assert "BYTE_STREAM_SPLIT" in encodings["intensity.list.element"]


def test_legacy_int32_scan_reads_as_a_component_list(tmp_path):
    """mz files written before mz.scan became list<int32> load and validate in the current shape."""
    from qpx.core.data import MzSpectra
    from qpx.core.engine import create_engine
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    _make_mini_mzml(d / "run_i.mzML", [(1, 1, 60.0), (2, 2, 60.5)])
    current = tmp_path / "current.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(current)
    table = pq.read_table(str(current))
    scalar_scan = pa.array([scan[0] for scan in table.column("scan").to_pylist()], pa.int32())
    legacy = tmp_path / "legacy.mz.parquet"
    pq.write_table(table.set_column(table.schema.get_field_index("scan"), pa.field("scan", pa.int32()), scalar_scan), str(legacy))

    spectra = MzSpectra.from_file(legacy)
    assert spectra.to_arrow().column("scan").to_pylist() == [[1], [2]]
    assert not [issue for issue in spectra.validate().issues if issue.column == "scan"]

    engine = create_engine()
    engine.register_parquet_files("mz", [legacy, legacy])
    assert engine.execute("SELECT scan FROM mz").fetchall() == [([1],), ([2],), ([1],), ([2],)]


def test_total_ion_current_is_the_reported_tic(tmp_path):
    """The mzML TIC (MS:1000285) is kept; summed peaks stand in only when it is absent."""
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    _make_mini_mzml(d / "run_j.mzML", [(1, 1, 60.0)], tic=1000.0)
    _make_mini_mzml(d / "run_k.mzML", [(1, 1, 60.0)])
    out = tmp_path / "out.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    rows = pq.read_table(str(out), columns=["run_file_name", "total_ion_current"]).to_pylist()
    assert {row["run_file_name"]: row["total_ion_current"] for row in rows} == {"run_j": 1000.0, "run_k": 60.0}


@pytest.mark.parametrize(
    ("cv_param", "column", "value"),
    [
        (
            '<cvParam cvRef="MS" accession="MS:1002476" name="ion mobility drift time" value="25.5" '
            'unitAccession="UO:0000028" unitName="millisecond" unitCvRef="UO" />',
            "drift_time",
            25.5,
        ),
        (
            '<cvParam cvRef="MS" accession="MS:1001581" name="FAIMS compensation voltage" value="-45.0" '
            'unitAccession="UO:0000218" unitName="volt" unitCvRef="UO" />',
            "compensation_voltage",
            -45.0,
        ),
    ],
)
def test_drift_time_and_faims_voltage_have_their_own_columns(tmp_path, cv_param, column, value):
    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    path = d / "run.mzML"
    _make_mini_mzml(path, [(2, 1, 60.0)])
    path.write_text(path.read_text().replace("<scan>", "<scan>" + cv_param))
    out = tmp_path / "out.mz.parquet"
    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    row = pq.read_table(str(out)).to_pylist()[0]
    assert row[column] == pytest.approx(value)
    assert row["inverse_ion_mobility"] is None


def test_per_peak_ion_mobility_is_kept_with_its_unit(tmp_path):
    import numpy as np
    import pyopenms as oms

    from qpx.transforms.spectra_mapping import SpectraMappingTransform

    d = tmp_path / "mzml"
    d.mkdir()
    spectrum = oms.MSSpectrum()
    spectrum.setMSLevel(1)
    spectrum.setRT(60.0)
    spectrum.setNativeID("scan=1")
    spectrum.set_peaks(([100.0, 200.0], [10.0, 20.0]))
    mobility = oms.FloatDataArray()
    mobility.setName("Ion Mobility")
    mobility.set_data(np.array([0.8, 0.9], dtype=np.float32))
    spectrum.setFloatDataArrays([mobility])
    experiment = oms.MSExperiment()
    experiment.addSpectrum(spectrum)
    oms.MzMLFile().store(str(d / "run.mzML"), experiment)
    out = tmp_path / "out.mz.parquet"

    SpectraMappingTransform(mzml_directory=d).write_mz_parquet_from_dir(out)

    row = pq.read_table(str(out)).to_pylist()[0]
    assert row["ion_mobility_array"] == pytest.approx([0.8, 0.9])
    assert row["ion_mobility_array_unit"] == "ms"


def test_cli_adds_the_mz_rows_to_the_ontology_of_a_dataset(mzml_dir, tmp_path):
    """Written beside a dataset's ontology view, the mz view gets its rows and a recorded integrity still verifies;
    a standalone file gets no ontology view."""
    from qpx.cli.convert.mz import convert_mz_cmd
    from qpx.cli.convert.postprocess import _maybe_compute_integrity
    from qpx.dataset import Dataset
    from qpx.writers import DatasetWriter
    from qpx.writers.ontology import OntologyWriter
    from tests.conftest import make_dataset_record

    dataset = tmp_path / "dataset"
    dataset.mkdir()
    row = {"field_name": "ms_level", "view": "mz", "ontology_name": "ms level", "ontology_accession": "MS:1000511"}
    other = {"field_name": "qvalue", "view": "psm", "ontology_name": "qvalue", "ontology_accession": None}
    with OntologyWriter(dataset / "ds.ontology.parquet", creator="qpx") as writer:
        writer.write_batch([row, other])
    with DatasetWriter(dataset / "ds.dataset.parquet") as writer:
        writer.write_batch([make_dataset_record()])
    _maybe_compute_integrity(dataset, "ds", True)
    result = CliRunner().invoke(convert_mz_cmd, ["--mzml-dir", str(mzml_dir), "--output", str(dataset / "ds.mz.parquet")])
    assert result.exit_code == 0, result.output

    rows = pq.read_table(dataset / "ds.ontology.parquet").to_pylist()
    terms = {(entry["view"], entry["field_name"]): entry["ontology_accession"] for entry in rows}
    assert terms[("mz", "ms_level")] == "MS:1000511"
    assert terms[("mz", "scan_start_time")] == "MS:1000016"
    # The rows of other views are kept as they are.
    assert terms[("psm", "qvalue")] is None
    with Dataset(str(dataset), file_prefix="ds") as ds:
        assert ds.verify_integrity() == {"errors": [], "warnings": []}

    standalone = tmp_path / "standalone"
    result = CliRunner().invoke(convert_mz_cmd, ["--mzml-dir", str(mzml_dir), "--output", str(standalone / "ds.mz.parquet")])
    assert result.exit_code == 0, result.output
    assert sorted(path.name for path in standalone.iterdir()) == ["ds.mz.parquet"]


def test_cli_warns_that_a_file_without_the_dataset_prefix_stays_outside_it(mzml_dir, tmp_path):
    """A bare mz.parquet beside a dataset's ontology view gets no rows in it, and a warning says so."""
    from qpx.cli.convert.mz import convert_mz_cmd
    from qpx.writers.ontology import OntologyWriter

    dataset = tmp_path / "dataset"
    dataset.mkdir()
    row = {"field_name": "qvalue", "view": "psm", "ontology_name": "qvalue", "ontology_accession": None}
    with OntologyWriter(dataset / "ds.ontology.parquet", creator="qpx") as writer:
        writer.write_batch([row])
    result = CliRunner().invoke(convert_mz_cmd, ["--mzml-dir", str(mzml_dir), "--output", str(dataset / "mz.parquet")])
    assert result.exit_code == 0, result.output
    assert "mz.parquet is not named <prefix>.mz.parquet" in result.stderr
    assert [entry["view"] for entry in pq.read_table(dataset / "ds.ontology.parquet").to_pylist()] == ["psm"]
