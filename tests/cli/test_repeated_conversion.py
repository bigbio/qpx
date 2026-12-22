"""A conversion into the folder of an earlier one leaves the dataset that it writes into an empty folder, or stops."""

import re
import shutil
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.main import qpx_main
from qpx.dataset import Dataset
from tests.converters.test_conversion_summary import _prepare_ms_info_parquet
from tests.converters.test_diann_mz_adapter import _write_ms2_info
from tests.converters.test_fragpipe_isobaric import _plex
from tests.converters.test_maxquant_channels import _MSMS, TMT10, _reporter, _write_tsv
from tests.converters.test_maxquant_channels import _write_inputs as _maxquant_inputs
from tests.converters.test_mzidentml_topdown import MZID
from tests.converters.test_openms_consensus import _TMT_CONSENSUSXML
from tests.converters.test_proteome_discoverer_converter import _input_files, _proteins, _psm_row
from tests.converters.test_quantms_msstats_converter import _write_sdrf
from tests.converters.test_toppic_converter import PRSM_XML

_EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
_FASTA = _EXAMPLES / "fasta" / "Homo-sapiens.fasta"
_ANDES = ["andes", "--andes-dir", _EXAMPLES / "andes", "--no-mudata"]
_CDAP = ["cdap", "--psm-dir", _EXAMPLES / "cdap"]
_DIANN_SMALL = _EXAMPLES / "diann" / "small"
_DIANN = ["diann", "--report-path", _DIANN_SMALL / "diann_report.tsv", "--no-mudata"]
_SPECTRONAUT = ["spectronaut", "--report-path", _EXAMPLES / "spectronaut" / "small" / "spectronaut_report.tsv"]
# Written by every conversion, and different each time.
_VOLATILE = ("analysis_id", "creation_date", "packaged_at", "file_checksums", "file_sizes_bytes")


def _file(folder: Path, name: str, text: str) -> Path:
    path = folder / name
    path.write_text(text, encoding="utf-8")
    return path


def _sdrf(folder: Path, runs: dict[str, list[str]]) -> Path:
    _write_sdrf(folder / "in.sdrf.tsv", runs)
    return folder / "in.sdrf.tsv"


def _diann(folder):
    _prepare_ms_info_parquet(_DIANN_SMALL / "mzml", folder)
    [ms_info] = folder.glob("*_ms_info.parquet")
    scans = pd.read_parquet(ms_info).assign(precursor_charge=2)
    scans.to_parquet(ms_info, index=False)
    spectra = [(scan, 2, [100.0], [1.0]) for scan in scans["scan"]]
    _write_ms2_info(folder / ms_info.name.replace("_ms_info", "_ms2_info"), spectra)
    metadata = ["--sdrf-file", _DIANN_SMALL / "PXD019909-DIA.sdrf.tsv", "--fasta", _FASTA]
    return [*_DIANN, *metadata, "--fragments", "--mzml-info-folder", folder]


def _fragpipe(folder):
    _plex(folder)
    return ["fragpipe", "--annotation-file", folder / "annotation.txt", "--psm-file", folder / "psm.tsv"]


def _fragpipe_quantified(folder):
    return [*_fragpipe(folder), "--ion-file", folder / "ion.tsv", "--pg-file", folder / "protein.tsv"]


def _maxquant(folder):
    evidence, protein_groups, sdrf = _maxquant_inputs(folder, TMT10, TMT10, 0)
    columns, row = evidence.read_text(encoding="utf-8").splitlines()
    evidence.write_text(f"{columns}\tProteins\n{row}\tP1\n", encoding="utf-8")
    corrected = [pair for pair in _reporter(len(TMT10), 0, " EXP1") if "corrected" in pair[0]]
    site = [("Protein", "P1"), ("Position", "12"), *corrected]
    sites = _write_tsv(folder / "Phospho (STY)Sites.txt", site)
    msms = _file(folder, "msms.txt", _MSMS)
    tables = ["--evidence-file", evidence, "--protein-groups-file", protein_groups, "--msms-file", msms, "--sites-file", sites]
    return ["maxquant", *tables, "--sdrf-file", sdrf]


def _maxquant_features(folder):
    return _maxquant(folder)[:3]


def _mzidentml(example):
    return ["mzidentml", "--mzid-path", _EXAMPLES / "mzidentml" / "xl" / f"{example}_1_3_0_draft.mzid.gz"]


def _mzidentml_top_down(folder):
    return ["mzidentml", "--top-down", "--mzid-path", _file(folder, "topdown.mzid", MZID)]


def _openms(folder):
    consensusxml = _file(folder, "in.consensusXML", _TMT_CONSENSUSXML)
    return ["openms-consensus", "--consensusxml", consensusxml, "--no-mudata"]


def _openms_described(folder):
    fasta = _file(folder, "in.fasta", ">sp|P12345|TEST_HUMAN Test GN=TEST\nMPEPTIDEK\n")
    return [*_openms(folder), "--sdrf-file", _sdrf(folder, {"run_01.mzML": ["TMT126", "TMT127"]}), "--fasta", fasta]


def _proteome_discoverer(folder, rows=1):
    psms = folder / f"PSMs_{rows}.txt"
    pd.DataFrame([_psm_row()]).head(rows).to_csv(psms, sep="\t", index=False)
    input_files = _input_files(folder)
    return ["proteome-discoverer", "--psm-file", psms, "--input-files", input_files]


def _proteome_discoverer_groups(folder):
    return [*_proteome_discoverer(folder), "--proteins-file", _proteins(folder)]


def _msstats(folder):
    row = {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "Charge": 2, "Run": "run1", "Intensity": 100.0}
    pd.DataFrame([row]).to_csv(folder / "msstats.csv", index=False)
    sdrf = _sdrf(folder, {"run1.mzML": ["label free sample"]})
    return ["quantms-msstats", "--msstats-file", folder / "msstats.csv", "--sdrf-file", sdrf]


def _toppic(folder):
    return ["toppic", "--prsm-path", _file(folder, "prsm.xml", PRSM_XML)]


def _spectronaut_proteins(folder):
    report = {"PG.ProteinGroups": "P12345", "PG.Genes": "GENE1", "[1] runA.raw.PG.Quantity": "12.5"}
    pd.DataFrame([report]).to_csv(folder / "proteins.tsv", sep="\t", index=False)
    return ["spectronaut", "--report-path", folder / "proteins.tsv", "--fragments"]


def _andes_not_quantified(folder):
    bundle = shutil.copytree(_EXAMPLES / "andes", folder / "andes", ignore=shutil.ignore_patterns("quantms.*"))
    return ["andes", "--andes-dir", bundle, "--no-mudata", "--fasta", _FASTA]


# Each command with every view it can write, and with fewer.
_CONVERSIONS = {
    "andes": lambda _: [*_ANDES, "--fasta", _FASTA],
    "andes, no FASTA": lambda _: _ANDES,
    "cdap": lambda _: _CDAP,
    "cdap, psm": lambda _: [*_CDAP, "--view", "psm"],
    "diann": _diann,
    "diann, report": lambda _: _DIANN,
    "fragpipe": _fragpipe_quantified,
    "fragpipe, psm": _fragpipe,
    "maxquant": _maxquant,
    "maxquant, evidence": _maxquant_features,
    "mzidentml": lambda _: _mzidentml("scores_and_thresholds"),
    "mzidentml, top-down": _mzidentml_top_down,
    "openms-consensus": _openms_described,
    "openms-consensus, no SDRF or FASTA": _openms,
    "openms-consensus, psm": lambda folder: [*_openms(folder), "--view", "psm"],
    "proteome-discoverer": _proteome_discoverer_groups,
    "proteome-discoverer, psm": _proteome_discoverer,
    "quantms-msstats": _msstats,
    "spectronaut": lambda _: [*_SPECTRONAUT, "--fragments"],
    "spectronaut, no fragments": lambda _: _SPECTRONAUT,
    "toppic": _toppic,
}


def _convert(arguments: list, output: Path, *options):
    """Convert *arguments* to the dataset ``x`` of *output*."""
    arguments = ["convert", *arguments, "--output-folder", output, "--output-prefix", "x", *options]
    return CliRunner().invoke(qpx_main, [str(argument) for argument in arguments])


def _converted(arguments: list, output: Path, *options) -> Path:
    result = _convert(arguments, output, *options)
    assert result.exit_code == 0, result.output
    return output


def _contents(folder: Path) -> dict:
    """The files of *folder*: the rows of a Parquet file in any order, but for the columns that differ each time, or its
    bytes."""
    contents = {}
    for path in folder.iterdir():
        if path.suffix == ".parquet":
            table = pq.read_table(path)
            table = table.drop_columns([name for name in _VOLATILE if name in table.column_names])
            contents[path.name] = sorted(map(repr, table.to_pylist()))
        else:
            contents[path.name] = path.read_bytes()
    return contents


def _bytes(folder: Path) -> dict[str, bytes]:
    return {path.name: path.read_bytes() for path in folder.iterdir()}


def _assert_provenance_lists_the_views(output: Path) -> None:
    """The steps list the views that the conversion wrote, and none that it did not."""
    written = {path.name.split(".")[1] for path in output.glob("x.*.parquet")} - {"dataset", "provenance"}
    steps = pq.read_table(output / "x.provenance.parquet").column("output_views").to_pylist()
    assert {view for views in steps for view in views or ()} == written


@pytest.mark.parametrize("conversion", _CONVERSIONS)
def test_a_conversion_replaces_the_views_it_writes_and_no_other(tmp_path, conversion):
    """Repeated, it leaves the same dataset. A view of that dataset which it does not write would be read with the new
    ones, so it stops the conversion before any file changes."""
    arguments = _CONVERSIONS[conversion](tmp_path)
    output = _converted(arguments, tmp_path / "out")
    _assert_provenance_lists_the_views(output)
    first = _contents(output)
    assert _contents(_converted(arguments, output)) == first

    names = {*(f"x.{view}.parquet" for view in Dataset.structure_names()), "x.ae.h5ad", "x.de.zarr", "x.sdrf.tsv"}
    # Every conversion replaces the ontology view, though the top-down ones write none.
    others = names - set(first) - {"x.ontology.parquet"}
    for name in others:
        (output / name).write_bytes(b"other")
    before = _bytes(output)
    result = _convert(arguments, output)
    assert result.exit_code == 1
    listed = re.search(r"holds (.*) of an earlier dataset", result.output)
    assert set(listed.group(1).split(", ")) == others
    assert _bytes(output) == before


# A conversion, and one with the same options that has no row for some of the views.
_WITHOUT_A_ROW = {
    "diann": lambda _: (_DIANN, [*_DIANN, "--qvalue-threshold", "0"]),
    "mzidentml": lambda _: (_mzidentml("scores_and_thresholds"), _mzidentml("multiple_spectra_per_id")),
    "proteome-discoverer": lambda folder: (_proteome_discoverer(folder), _proteome_discoverer(folder, rows=0)),
    "spectronaut": lambda _: ([*_SPECTRONAUT, "--fragments"], [*_SPECTRONAUT, "--fragments", "--qvalue-threshold", "0"]),
    "toppic": lambda folder: (_toppic(folder), [*_toppic(folder), "--max-qvalue", "0"]),
}


@pytest.mark.parametrize("command", _WITHOUT_A_ROW)
def test_a_view_without_a_row_this_time_is_removed(tmp_path, command):
    """The dataset is the one of an empty folder, and its provenance does not list the view either."""
    earlier, arguments = _WITHOUT_A_ROW[command](tmp_path)
    alone = _converted(arguments, tmp_path / "alone")
    _assert_provenance_lists_the_views(alone)
    output = _converted(earlier, tmp_path / "out")
    assert set(_bytes(output)) > set(_bytes(alone))
    assert _contents(_converted(arguments, output)) == _contents(alone)


# A conversion whose input has nothing that some views are written from, and those views.
_WITHOUT_THE_INPUT = {
    "andes, not quantified": (_andes_not_quantified, {"feature", "pg", "protein"}),
    "openms-consensus, FASTA without feature or pg": (
        lambda folder: [*_openms_described(folder), "--view", "psm"],
        {"feature", "pg", "protein", "run", "sample"},
    ),
    "spectronaut, protein report": (_spectronaut_proteins, {"feature", "fragment"}),
}


@pytest.mark.parametrize("conversion", _WITHOUT_THE_INPUT)
def test_a_view_that_the_input_cannot_give_is_not_removed(tmp_path, conversion):
    """The command would not write it, whatever its options, so it stops as for the views that it never writes."""
    arguments, views = _WITHOUT_THE_INPUT[conversion]
    arguments = arguments(tmp_path)
    alone = _converted(arguments, tmp_path / "alone")
    assert not any((alone / f"x.{view}.parquet").exists() for view in views)
    output = tmp_path / "out"
    output.mkdir()
    for view in {*views, "psm", "ontology"}:
        (output / f"x.{view}.parquet").write_bytes(b"earlier")
    result = _convert(arguments, output)
    assert result.exit_code == 1
    listed = set(re.search(r"holds (.*) of an earlier dataset", result.output).group(1).split(", "))
    assert {f"x.{view}.parquet" for view in views} <= listed
    assert set(_bytes(output).values()) == {b"earlier"}


@pytest.mark.parametrize("conversion", ["andes, no FASTA", "diann, report", "openms-consensus, no SDRF or FASTA", "spectronaut"])
def test_an_sdrf_without_a_row_gives_no_view(tmp_path, conversion):
    """Nor does the provenance list the sample and run views, which it does for an SDRF with rows."""
    header = _file(tmp_path, "header.sdrf.tsv", "source name\tcomment[data file]\tcomment[label]\n")
    output = _converted([*_CONVERSIONS[conversion](tmp_path), "--sdrf-file", header], tmp_path / "out")
    assert not (output / "x.sample.parquet").exists()
    _assert_provenance_lists_the_views(output)


@pytest.mark.parametrize("prefix", ["../x", "a/x", ""])
def test_the_prefix_is_no_path(tmp_path, prefix):
    """Its files would be written to one folder the first time and to another the next."""
    (tmp_path / "out" / "a").mkdir(parents=True)
    result = _convert(_toppic(tmp_path), tmp_path / "out", "--output-prefix", prefix)
    assert result.exit_code == 2
    assert "cannot be empty or a path" in result.output
    assert not list(tmp_path.rglob("*.parquet"))


def test_an_empty_prefix_is_the_default_one_of_cdap(tmp_path):
    """The views of an earlier conversion are found under the name that the converter gives them."""
    output = _converted(_CDAP, tmp_path / "out", "--output-prefix", "")
    result = _convert([*_CDAP, "--view", "psm"], output, "--output-prefix", "")
    assert "holds cdap.feature.parquet, cdap.pg.parquet of an earlier dataset" in result.output


def _report_as_a_view(_folder, output):
    report = output / "x.feature.parquet"
    pd.read_csv(_DIANN_SMALL / "diann_report.tsv", sep="\t").to_parquet(report, index=False)
    return ["diann", "--report-path", report, "--no-mudata"], report


def _software_config_as_a_view(_folder, output):
    config = _file(output, "x.h5mu", '{"parameter": 1}')
    return [*_ANDES, "--software-name", "workflow", "--software-config", config], config


def _link_to_a_view(folder, output):
    arguments = _openms(folder)
    [source] = folder.glob("*.consensusXML")
    source.rename(output / "x.feature.parquet")
    source.symlink_to(output / "x.feature.parquet")
    return arguments, source


def _file_of_a_folder_as_a_view(folder, output, name="psms", view="psm"):
    bundle = shutil.copytree(_EXAMPLES / "andes", folder / "andes")
    source = bundle / f"{name}.parquet"
    source.rename(output / f"x.{view}.parquet")
    source.symlink_to(output / f"x.{view}.parquet")
    return ["andes", "--andes-dir", bundle, "--no-mudata"], source


def _parameters_of_a_folder_as_a_view(folder, output):
    return _file_of_a_folder_as_a_view(folder, output, "search_params", "dataset")


def _table_as_the_sdrf_copy(folder, output):
    arguments = _msstats(folder)
    table = Path(arguments[arguments.index("--msstats-file") + 1])
    (output / "x.sdrf.tsv").symlink_to(table)
    return arguments, table


@pytest.mark.parametrize(
    "inputs",
    [
        _report_as_a_view,
        _software_config_as_a_view,
        _link_to_a_view,
        _file_of_a_folder_as_a_view,
        _parameters_of_a_folder_as_a_view,
        _table_as_the_sdrf_copy,
    ],
)
def test_a_conversion_does_not_replace_its_input(tmp_path, inputs):
    """An input with the name of a file of the dataset would be overwritten, or removed without a new one."""
    output = tmp_path / "out"
    output.mkdir()
    arguments, source = inputs(tmp_path, output)
    before = source.read_bytes()
    [name] = _bytes(output)
    result = _convert(arguments, output)
    assert result.exit_code == 1
    assert f"would replace {name}, which it reads" in result.output
    assert source.read_bytes() == before
    assert list(_bytes(output)) == [name]


@pytest.mark.parametrize(("name", "written"), [("pg", "protein"), ("feature", "pepmap")])
def test_the_prefix_can_hold_the_name_of_a_view(tmp_path, name, written):
    """The view is named at the end of the path: MaxQuant's protein view of x.pg.parquet is not one of x.protein.parquet."""
    arguments = _maxquant(tmp_path)
    alone = _converted(arguments, tmp_path / "alone")
    output = _converted(arguments, tmp_path / "out", "--output-prefix", f"x.{name}.parquet")
    assert (alone / f"x.{written}.parquet").is_file()
    assert sorted(_bytes(output)) == [path.replace("x.", f"x.{name}.parquet.", 1) for path in sorted(_bytes(alone))]


@pytest.mark.parametrize("options", [["--no-mudata"], ["--mudata", "--qvalue-threshold", "0"]])
def test_no_earlier_mudata_view_stays(tmp_path, options):
    """It would hold the earlier views, whether this conversion is told to write none or has nothing to write one from."""
    pytest.importorskip("mudata")
    output = _converted([*_DIANN, "--mudata"], tmp_path / "out")
    assert (output / "x.h5mu").is_file()
    _converted([*_DIANN, *options], output)
    assert not (output / "x.h5mu").exists()


def test_another_fasta_fills_the_protein_view_anew(tmp_path):
    """The protein view and what the pg view takes from it are those of the FASTA given last."""
    old = _file(tmp_path, "old.fasta", ">sp|Q7Z6J6|FRMD5_HUMAN Old GN=OLD\nLSSVPR\n")
    new = _file(tmp_path, "new.fasta", ">sp|Q7Z6J6|FRMD5_HUMAN New GN=NEW\nMKLSSVPR\n")
    output = _converted([*_ANDES, "--fasta", old], tmp_path / "out")
    alone = _converted([*_ANDES, "--fasta", new], tmp_path / "alone")
    assert _contents(_converted([*_ANDES, "--fasta", new], output)) == _contents(alone)
    assert "MKLSSVPR" in pq.read_table(output / "x.protein.parquet").column("sequence").to_pylist()


@pytest.mark.parametrize("view", ["psm", "feature"])
def test_a_partitioned_view_in_the_folder_is_no_evidence_for_a_protein(tmp_path, view):
    """Its files name no dataset: the sequence coverage is that of the peptides in this one, the first time and the next."""
    fasta = _file(tmp_path, "in.fasta", ">sp|P09669|COX6C_HUMAN Test GN=TEST\nPEPTIDEKMAPEVLPKPR\n")
    arguments = [*_DIANN, "--fasta", fasta]
    alone = _contents(_converted(arguments, tmp_path / "alone"))
    output, aside = tmp_path / "out", tmp_path / view
    for folder in (output, aside):
        folder.mkdir()
    pq.write_table(pa.table({"sequence": ["PEPTIDEK"], "protein_accessions": [["P09669"]]}), aside / "part-0.parquet")
    for _ in range(2):
        aside.rename(output / view)
        _converted(arguments, output)
        (output / view).rename(aside)
        assert _contents(output) == alone


@pytest.mark.parametrize("step", ["_preserve_sdrf", "_log_summary"])
def test_a_conversion_that_fails_leaves_the_earlier_dataset(tmp_path, monkeypatch, step):
    """The new files, the copy of the SDRF too, take the place of the earlier ones only once all of them are written."""
    arguments = _msstats(tmp_path)
    output = _converted(arguments, tmp_path / "out")
    before = _bytes(output)
    written = []

    def fail(folder, *_args):
        written.extend(path.name for path in folder.glob("*.parquet"))
        raise RuntimeError("no space left")

    monkeypatch.setattr(f"qpx.cli.convert.postprocess.{step}", fail)
    assert _convert(arguments, output).exit_code == 1
    assert "x.feature.parquet" in written
    assert _bytes(output) == before


def test_other_files_of_the_folder_stay(tmp_path):
    """Those of datasets with another prefix, and those that are no view of this one."""
    output = _converted(_ANDES, tmp_path / "out")
    others = ("y.site.parquet", "x.y.protein.parquet", "xy.sdrf.tsv", "x.proteins.tsv", "x.ae.csv")
    for name in others:
        (output / name).write_bytes(b"other")
    _converted(_ANDES, output)
    assert {name: (output / name).read_bytes() for name in others} == dict.fromkeys(others, b"other")


def test_a_dataset_beside_one_whose_prefix_begins_with_its_own(tmp_path):
    """The files of the dataset x.a are no views of x."""
    alone = _contents(_converted(_ANDES, tmp_path / "alone"))
    output = _converted(_ANDES, tmp_path / "out", "--output-prefix", "x.a")
    longer = _bytes(output)
    both = _contents(_converted(_ANDES, output))
    assert {name: rows for name, rows in both.items() if name not in longer} == alone
    assert {name: content for name, content in _bytes(output).items() if name in longer} == longer


def test_a_link_beside_the_views_to_the_sdrf_stays_a_link(tmp_path):
    """A copy in its place would not follow the edits of the SDRF."""
    arguments = _msstats(tmp_path)
    sdrf = arguments[-1]
    link = tmp_path / "out" / "x.sdrf.tsv"
    link.parent.mkdir()
    link.symlink_to(sdrf)
    for organism in ("Homo sapiens", "Homo sapiens", "Mus musculus"):
        sdrf.write_text(sdrf.read_text(encoding="utf-8").replace("Homo sapiens", organism), encoding="utf-8")
        output = _converted([*arguments[:-1], link], link.parent)
        assert link.is_symlink()
        assert pq.read_table(output / "x.sample.parquet").column("organism").to_pylist() == [organism]


@pytest.mark.parametrize("command", ["quantms-msstats", "sdrf"])
def test_another_sdrf_replaces_a_link_beside_the_views(tmp_path, command):
    """And not the SDRF that the link names."""
    arguments = _msstats(tmp_path)
    sdrf = arguments[-1]
    before = sdrf.read_text(encoding="utf-8")
    link = tmp_path / "out" / "x.sdrf.tsv"
    link.parent.mkdir()
    link.symlink_to(sdrf)
    other = _file(tmp_path, "other.sdrf.tsv", before.replace("Homo sapiens", "Mus musculus"))
    _converted([*(["sdrf"] if command == "sdrf" else arguments[:-2]), "--sdrf-file", other], link.parent)
    assert link.read_bytes() == other.read_bytes()
    assert sdrf.read_text(encoding="utf-8") == before


def test_an_sdrf_that_cannot_be_copied_leaves_the_earlier_copy(tmp_path, monkeypatch):
    """Where convert sdrf writes into the folder of the dataset itself."""
    arguments = ["sdrf", "--sdrf-file", _sdrf(tmp_path, {"run1.mzML": ["label free sample"]})]
    output = _converted(arguments, tmp_path / "out")
    before = (output / "x.sdrf.tsv").read_bytes()

    def fail(_source, target):
        Path(target).write_bytes(before[:10])
        raise OSError("no space left")

    monkeypatch.setattr("qpx.cli.convert.postprocess.shutil.copyfile", fail)
    corrected = _file(tmp_path, "corrected.sdrf.tsv", before.decode().replace("Homo sapiens", "Mus musculus"))
    assert _convert([*arguments[:-1], corrected], output).exit_code == 1
    assert (output / "x.sdrf.tsv").read_bytes() == before


def test_an_sdrf_that_is_copied_out_of_the_folder_leaves_the_copy_there(tmp_path):
    """Convert sdrf takes a prefix that is a path."""
    arguments = ["sdrf", "--sdrf-file", _sdrf(tmp_path, {"run1.mzML": ["label free sample"]})]
    output = _converted(arguments, tmp_path / "out")
    before = _bytes(output)
    _converted(arguments, output, "--output-prefix", "../x")
    assert _bytes(output) == before


def test_the_sdrf_beside_the_views_is_the_one_given_last(tmp_path):
    """A corrected SDRF replaces the copy of the earlier one, and that copy can be given itself."""
    arguments = _msstats(tmp_path)
    output = _converted(arguments, tmp_path / "out")
    copy = output / "x.sdrf.tsv"
    corrected = _file(tmp_path, "corrected.sdrf.tsv", copy.read_text(encoding="utf-8").replace("Homo sapiens", "Mus musculus"))
    for given in (corrected, copy):
        _converted([*arguments[:-1], given], output)
        assert copy.read_bytes() == corrected.read_bytes()
        assert pq.read_table(output / "x.sample.parquet").column("organism").to_pylist() == ["Mus musculus"]


def test_the_integrity_record_is_that_of_the_new_files(tmp_path):
    """It leaves out the folder of a conversion that was killed before its files took their place."""
    output = _converted([*_ANDES, "--fasta", _FASTA], tmp_path / "out", "--compute-integrity")
    killed = output / ".qpx-killed"
    killed.mkdir()
    (killed / "x.feature.parquet").write_bytes((output / "x.feature.parquet").read_bytes())
    _converted([*_ANDES, "--fasta", _FASTA], output, "--compute-integrity")
    with Dataset(output, file_prefix="x") as dataset:
        record = dataset.dataset_meta.to_df().iloc[0]
        assert set(dict(record["file_row_counts"])) == {path.name for path in output.glob("*.parquet")}
        assert dataset.verify_integrity() == {"errors": [], "warnings": []}
