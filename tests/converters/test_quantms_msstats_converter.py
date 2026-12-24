"""Regression tests for QuantMS MSstats plus SDRF conversion."""

from __future__ import annotations

import json
import re
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.main import qpx_main
from qpx.converters.quantms_msstats import QuantmsMsstatsConverter
from qpx.core.data import FeatureSchema

_TMT6_LABELS = ["TMT126", "TMT127", "TMT128", "TMT129", "TMT130", "TMT131"]


def _write_sdrf(path: Path, runs: dict[str, list[str]]) -> None:
    records = []
    sample_number = 1
    for run_file, labels in runs.items():
        for label in labels:
            records.append(
                {
                    "source name": f"S{sample_number}",
                    "comment[data file]": run_file,
                    "comment[label]": label,
                    "characteristics[organism]": "Homo sapiens",
                    "characteristics[organism part]": "cell",
                    "characteristics[biological replicate]": str(sample_number),
                }
            )
            sample_number += 1
    pd.DataFrame(records).to_csv(path, sep="\t", index=False)


def _convert(msstats: Path, sdrf: Path, output: Path, prefix: str = "test") -> Path:
    # Two-row batches so the small inputs still span several batches.
    with patch("qpx.converters.quantms_msstats.converter._BATCH_SIZE", 2):
        QuantmsMsstatsConverter(max_cpus=24).convert(
            msstats_file=msstats,
            sdrf_file=sdrf,
            output_folder=output,
            output_prefix=prefix,
            project_accession="PXDTEST",
        )
    return output / f"{prefix}.feature.parquet"


def test_lfq_conversion_writes_only_supported_views(tmp_path):
    """LFQ rows map through SDRF without fabricating PSM or PG output."""
    sdrf = tmp_path / "lfq.sdrf.tsv"
    msstats = tmp_path / "lfq_msstats_in.csv"
    output = tmp_path / "output"
    _write_sdrf(
        sdrf,
        {
            "run1.mzML": ["label free sample"],
            "run2.mzML": ["label free sample"],
        },
    )
    pd.DataFrame(
        [
            {
                "ProteinName": "P1",
                "PeptideSequence": "PEPTIDEK",
                "PrecursorCharge": 2,
                "Run": 1,
                "Intensity": 100.0,
                "Reference": "run1.mzML",
            },
            {
                "ProteinName": "P1;P2",
                "PeptideSequence": "PEPTM(Oxidation)IDEK",
                "PrecursorCharge": 3,
                "Run": 2,
                "Intensity": 200.0,
                "Reference": "run2.mzML",
            },
        ]
    ).to_csv(msstats, index=False)

    feature_path = _convert(msstats, sdrf, output)
    table = pq.read_table(feature_path)

    assert table.num_rows == 2
    assert not FeatureSchema.validate(table)
    assert table.column("run_file_name").to_pylist() == ["run1", "run2"]
    assert table.column("peptidoform").to_pylist() == [
        "PEPTIDEK",
        "PEPTM[UNIMOD:35]IDEK",
    ]
    assert table.column("unique").to_pylist() == [True, False]
    # One ProteinName does not say whether the peptide maps to proteins of other groups.
    assert table.column("is_group_unique").to_pylist() == [None, None]
    assert [values[0]["label"] for values in table.column("intensities").to_pylist()] == ["LFQ", "LFQ"]
    assert sum(values[0]["intensity"] for values in table.column("intensities").to_pylist()) == 300.0
    assert len(set(table.column("feature_id").to_pylist())) == 2

    expected = {
        "test.feature.parquet",
        "test.sample.parquet",
        "test.run.parquet",
        "test.dataset.parquet",
        "test.provenance.parquet",
        "test.ontology.parquet",
    }
    assert {path.name for path in output.iterdir()} == expected
    assert not (output / "test.psm.parquet").exists()
    assert not (output / "test.pg.parquet").exists()

    metadata = pq.ParquetFile(feature_path).metadata.metadata
    assert metadata[b"identity_composite"] == b"run_file_name,peptidoform,charge,rt,scan"
    provenance = pq.read_table(output / "test.provenance.parquet").to_pylist()
    config = json.loads(provenance[1]["config"])
    assert config["protein_aggregation"] == "not performed"


def test_peptide_under_several_protein_names_is_not_group_unique(tmp_path):
    """A sequence MSstats lists under two protein groups is shared by them."""
    sdrf = tmp_path / "lfq.sdrf.tsv"
    msstats = tmp_path / "lfq_msstats_in.csv"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    row = {"PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Run": 1, "Intensity": 100.0, "Reference": "run1.mzML"}
    pd.DataFrame([{**row, "ProteinName": "P1"}, {**row, "ProteinName": "P3"}]).to_csv(msstats, index=False)

    table = pq.read_table(_convert(msstats, sdrf, tmp_path / "output"))
    assert table.column("is_group_unique").to_pylist() == [False]


@pytest.mark.parametrize(
    ("names", "expected"),
    [
        (("P55011", "sp|P55011|S12A2_HUMAN"), (True, None)),
        (("P55011;P02768", "P02768;P55011"), (False, None)),
        (("P55011;P55011", "P55011"), (True, None)),
        (("P55011;P02768", "P02768;P55012"), (False, False)),
        (("P55011", "contam_P55011"), (False, False)),
        (("P55011", "P55011-2"), (False, False)),
    ],
)
def test_protein_names_of_one_group_are_one_group(tmp_path, names, expected):
    """Two ProteinName values naming the same accessions, in any form or order, are one group, not two."""
    sdrf = tmp_path / "lfq.sdrf.tsv"
    msstats = tmp_path / "lfq_msstats_in.csv"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    row = {"PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Run": 1, "Intensity": 100.0, "Reference": "run1.mzML"}
    pd.DataFrame([{**row, "ProteinName": name} for name in names]).to_csv(msstats, index=False)

    (feature,) = pq.read_table(_convert(msstats, sdrf, tmp_path / "output"), columns=["unique", "is_group_unique"]).to_pylist()
    assert (feature["unique"], feature["is_group_unique"]) == expected


@pytest.mark.parametrize("file_column", ["comment[data file]", "comment[datafile]"])
def test_a_name_several_runs_share_is_no_alias_of_any(tmp_path, file_column):
    """Rows match by data file, and an assay name of one run still names it; a shared one does not stop the conversion."""
    sdrf, msstats = tmp_path / "x.sdrf.tsv", tmp_path / "msstats_in.csv"
    _write_sdrf(sdrf, {f"file{number}.raw": ["label free sample"] for number in (1, 2, 3)})
    table = pd.read_csv(sdrf, sep="\t").rename(columns={"comment[data file]": file_column})
    table.assign(**{"comment[file uri]": "not available", "assay name": ["run 1", "run 1", "third"]}).to_csv(
        sdrf, sep="\t", index=False
    )
    row = {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Intensity": 100.0}
    references = ["file1.mzML", "file2.mzML", "third"]
    pd.DataFrame([{**row, "Run": number, "Reference": name} for number, name in enumerate(references, 1)]).to_csv(
        msstats, index=False
    )
    table = pq.read_table(_convert(msstats, sdrf, tmp_path / "output"))
    assert sorted(table.column("run_file_name").to_pylist()) == ["file1", "file2", "file3"]


@pytest.mark.parametrize(
    ("row", "expected"),
    [
        ({"Run": "13.mzXML"}, "13"),
        ({"Run": 12}, "13"),
        ({"Run": 14}, "16"),
        ({"Run": 13}, None),
        ({"Run": 13, "Reference": "15.mzML"}, "15"),
        ({"Run": 13, "Reference": "13"}, None),
        ({"Run": 15, "Reference": "13.mzML"}, "13"),
        ({"Run": "1_1_1", "Reference": "15.mzML_controllerType=0 controllerNumber=1 scan=7"}, "15"),
        ({"Run": 15, "Reference": "other.mzML"}, None),
        ({"Run": 15, "Reference": ""}, "15"),
        ({"Run": "shared"}, None),
        ({"Run": "shared", "Reference": "18.mzML"}, "18"),
        ({"Run": "moved"}, "17"),
        ({"Run": "16"}, "16"),
        ({"Run": "16.mzML"}, "16"),
        ({"Run": "14.mzXML"}, None),
        ({"Run": "1_1_1"}, "19"),
        ({"Run": "1_1_1", "Reference": "15.mzML"}, "15"),
        ({"Run": "original.raw"}, "19"),
        ({"Run": "not available"}, None),
        ({"Run": 15, "Reference": "C:\\data\\13.mzXML"}, "13"),
        ({"Run": "\t15\t", "Reference": "13.mzXML"}, "13"),
    ],
)
def test_a_row_takes_the_one_run_its_names_stand_for(tmp_path, row, expected):
    """The files and assays of PXD026543 are numbered apart: 13.mzXML is assay 12, and assay 13 is 15.mzXML.

    Beside a Reference, a number in Run is MSstats' own. A URI that names another row's file does not take its name,
    and a name with an extension is a file's, not an assay's: 14.mzXML is no run.
    """
    sdrf, msstats = tmp_path / "x.sdrf.tsv", tmp_path / "msstats_in.csv"
    _write_sdrf(sdrf, {f"{number}.mzXML": ["label free sample"] for number in (13, 15, 16, 17, 18, 19)})
    names = {
        "assay name": ["12", "13", "14", "shared", "shared", "1_1_1"],
        "comment[file uri]": [*(f"ftp://x/{name}.raw" for name in (16, 15, 16, "moved")), "not available", None],
        "comment[associated file uri]": [None, None, None, None, None, "ftp://x/original.raw"],
    }
    pd.read_csv(sdrf, sep="\t").assign(**names).to_csv(sdrf, sep="\t", index=False)
    feature = {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Intensity": 100.0}
    pd.DataFrame([{**feature, **row}]).to_csv(msstats, index=False)
    if expected is None:
        with pytest.raises(ValueError, match="1 of 1 QuantMS MSstats rows cannot be mapped to an SDRF data file"):
            _convert(msstats, sdrf, tmp_path / "output")
    else:
        assert pq.read_table(_convert(msstats, sdrf, tmp_path / "output"))["run_file_name"].to_pylist() == [expected]


@pytest.mark.parametrize(
    ("files", "value", "expected"),
    [
        (["A.wiff2", "B.wiff2"], "A.wiff2", "A"),
        (["A.mzML", "B.mzML"], "B.htrms", "B"),
        (["A .raw", "B.raw"], "A ", "A "),
        (["A.raw", "B.raw"], "A .mzML", "A"),
        (["A.d.tar.gz", "B.d.tar.gz"], "A.d", "A"),
        (["A.d.7z", "B.d.7z"], "B.mzML", "B.d.7z"),
        (["A.raw", "A.raw_1.mzML"], "A.raw_1", "A.raw_1"),
        (["A.raw", "A.raw_1.mzML"], "A.raw_controllerType=0 controllerNumber=1 scan=7", "A"),
        (["F-2n-1.DIA.raw", "F-2n-2.DIA.raw"], "F-2n-1.DIA", "F-2n-1.DIA"),
        (["A.wiff", "A.wiff.dia"], "A.wiff", "A"),
        (["A.wiff", "A.wiff.dia"], "A.wiff.dia", "A.wiff"),
    ],
)
def test_a_file_name_is_matched_as_it_stands_before_an_extension_is_taken_off(tmp_path, files, value, expected):
    """What looks like an extension can be a part of the name, as in the files of PXD054417 and IPX0003407000."""
    sdrf, msstats = tmp_path / "x.sdrf.tsv", tmp_path / "msstats_in.csv"
    _write_sdrf(sdrf, {name: ["label free sample"] for name in files})
    row = {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Intensity": 100.0}
    pd.DataFrame([{**row, "Run": 1, "Reference": value}, {**row, "Run": value, "Reference": ""}]).to_csv(msstats, index=False)
    runs = pq.read_table(_convert(msstats, sdrf, tmp_path / "output"))["run_file_name"].to_pylist()
    assert set(runs) == {expected}


@pytest.mark.parametrize("placeholder", ["N/A", "NA", "None", "Not applicable", "\tN/A\t"])
def test_a_placeholder_is_the_name_of_no_run(tmp_path, placeholder):
    """Not of the run A, which N/A ends with, nor of the one row whose assay name it is, so that A stays the name of its run."""
    sdrf, msstats = tmp_path / "x.sdrf.tsv", tmp_path / "msstats_in.csv"
    _write_sdrf(sdrf, {name: ["label free sample"] for name in ("A.raw", "B.raw")})
    pd.read_csv(sdrf, sep="\t").assign(**{"assay name": ["first", placeholder]}).to_csv(sdrf, sep="\t", index=False)
    row = {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Intensity": 100.0}
    names = [("B.raw", placeholder), (placeholder, "B.raw"), ("A", placeholder)]
    rows = [{**row, "PrecursorCharge": charge, "Run": run, "Reference": name} for charge, (run, name) in enumerate(names, 1)]
    pd.DataFrame(rows).to_csv(msstats, index=False)
    features = pq.read_table(_convert(msstats, sdrf, tmp_path / "output")).to_pylist()
    assert {feature["charge"]: feature["run_file_name"] for feature in features} == {1: "B", 2: "B", 3: "A"}
    pd.DataFrame([{**row, "Run": placeholder, "Reference": ""}]).to_csv(msstats, index=False)
    with pytest.raises(ValueError, match="1 of 1 QuantMS MSstats rows cannot be mapped to an SDRF data file"):
        _convert(msstats, sdrf, tmp_path / "output")


def test_a_further_column_of_the_table_does_not_name_its_run(tmp_path):
    """The names are those of Run and Reference, whatever else the table has."""
    sdrf, msstats = tmp_path / "x.sdrf.tsv", tmp_path / "msstats_in.csv"
    _write_sdrf(sdrf, {name: ["label free sample"] for name in ("A.raw", "B.raw")})
    row = {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Intensity": 100.0, "Run": "A.raw"}
    other = {
        name: "b" for name in ("protein", "run_name", "run_file", "run_file_name", "reference_name", "reference_file", "label")
    }
    pd.DataFrame([{**row, "Reference": "A.raw", **other}]).to_csv(msstats, index=False)
    [feature] = pq.read_table(_convert(msstats, sdrf, tmp_path / "output")).to_pylist()
    assert (feature["run_file_name"], feature["anchor_protein"]) == ("A", "P1")


@pytest.mark.parametrize("files", [("A.raw", "a.mzML"), ("A.raw", "A .raw")])
def test_data_files_of_one_name_are_rejected(tmp_path, files):
    """Names are compared in lower case and without spaces before the extension, so a row could be of either file."""
    sdrf, msstats = tmp_path / "x.sdrf.tsv", tmp_path / "msstats_in.csv"
    _write_sdrf(sdrf, {name: ["label free sample"] for name in files})
    row = {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "PrecursorCharge": 2, "Intensity": 100.0, "Run": "A.raw"}
    pd.DataFrame([row]).to_csv(msstats, index=False)
    with pytest.raises(ValueError, match="SDRF run alias 'a' maps to both"):
        _convert(msstats, sdrf, tmp_path / "output")


def test_quoted_comma_after_csv_sniff_sample_is_parsed(tmp_path):
    """A late quoted comma must not change the inferred CSV dialect."""
    sdrf = tmp_path / "lfq.sdrf.tsv"
    msstats = tmp_path / "lfq_msstats_in.csv"
    output = tmp_path / "output"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})

    common = {
        "ProteinName": "P1",
        "PeptideSequence": "PEPTIDEK",
        "Charge": 2,
        "Run": "run1",
        "Intensity": 100.0,
    }
    rows = [common] * 20_481
    rows.append(
        {
            **common,
            "ProteinName": "Interleukin-8,",
            "PeptideSequence": "QUOTEDK",
            "Intensity": 200.0,
        }
    )
    pd.DataFrame(rows).to_csv(msstats, index=False)

    table = pq.read_table(_convert(msstats, sdrf, output))

    assert table.num_rows == 2
    assert "Interleukin-8," in table.column("anchor_protein").to_pylist()


def test_tmt_channels_collapse_without_merging_locations(tmp_path):
    """TMT channel rows collapse per scan/RT while distinct Features remain separate, and an empty channel, 0 in MSstats, is null."""
    sdrf = tmp_path / "tmt.sdrf.tsv"
    msstats = tmp_path / "tmt_msstats_in.csv"
    output = tmp_path / "output"
    _write_sdrf(sdrf, {"plex.mzML": _TMT6_LABELS})

    rows = []
    for scan, rt in ((1, 100.0), (2, 101.0)):
        for channel in range(1, 7):
            rows.append(
                {
                    "ProteinName": "P1;P2",
                    "PeptideSequence": ".(TMT6plex)PEPTIDEK",
                    "Charge": 2,
                    "Channel": channel,
                    "RetentionTime": rt,
                    "Run": 1,
                    "Intensity": 0 if (scan, channel) == (1, 6) else scan * 100 + channel,
                    "Reference": f"plex.mzML_controllerType=0 controllerNumber=1 scan={scan}",
                }
            )
    pd.DataFrame(rows).to_csv(msstats, index=False)

    table = pq.read_table(_convert(msstats, sdrf, output))

    assert table.num_rows == 2
    assert table.column("peptidoform").to_pylist() == [
        "[UNIMOD:737]-PEPTIDEK",
        "[UNIMOD:737]-PEPTIDEK",
    ]
    assert table.column("scan").to_pylist() == [[1], [2]]
    assert table.column("rt").to_pylist() == [100.0, 101.0]
    intensities = table.column("intensities").to_pylist()
    assert [[entry["label"] for entry in values] for values in intensities] == [
        _TMT6_LABELS,
        _TMT6_LABELS,
    ]
    assert [entry["intensity"] or 0 for values in intensities for entry in values] == [row["Intensity"] for row in rows]
    assert intensities[0][-1]["intensity"] is None


@pytest.mark.parametrize("reference", ["run2.mzML", " run2.mzML", "C:\\data\\run2.mzML", "/data/run2.raw"])
def test_run_reference_conflict_is_rejected(tmp_path, reference):
    """Run and Reference may not resolve to different SDRF data files."""
    sdrf = tmp_path / "test.sdrf.tsv"
    msstats = tmp_path / "test.csv"
    _write_sdrf(
        sdrf,
        {
            "run1.mzML": ["label free sample"],
            "run2.mzML": ["label free sample"],
        },
    )
    pd.DataFrame(
        [
            {
                "ProteinName": "P1",
                "PeptideSequence": "PEPTIDEK",
                "Charge": 2,
                "Run": "run1",
                "Reference": reference,
                "Intensity": 100.0,
            }
        ]
    ).to_csv(msstats, index=False)

    with pytest.raises(ValueError, match="Run and Reference to different SDRF files"):
        _convert(msstats, sdrf, tmp_path / "output")


def test_unmapped_run_is_rejected(tmp_path):
    """Every quantitative row must resolve to a run declared by the SDRF."""
    sdrf = tmp_path / "test.sdrf.tsv"
    msstats = tmp_path / "test.csv"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    pd.DataFrame(
        [
            {
                "ProteinName": "P1",
                "PeptideSequence": "PEPTIDEK",
                "Charge": 2,
                "Run": "missing-run",
                "Intensity": 100.0,
            }
        ]
    ).to_csv(msstats, index=False)

    with pytest.raises(ValueError, match="cannot be mapped to an SDRF data file"):
        _convert(msstats, sdrf, tmp_path / "output")


@pytest.mark.parametrize("intensity", ["NaN", "inf", "-inf", "not-a-number"])
def test_nonfinite_intensity_is_rejected(tmp_path, intensity):
    """Invalid and non-finite quantities must not enter QPX output."""
    sdrf = tmp_path / "test.sdrf.tsv"
    msstats = tmp_path / "test.csv"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    pd.DataFrame(
        [
            {
                "ProteinName": "P1",
                "PeptideSequence": "PEPTIDEK",
                "Charge": 2,
                "Run": "run1",
                "Intensity": intensity,
            }
        ]
    ).to_csv(msstats, index=False)

    with pytest.raises(ValueError, match="contain invalid required values"):
        _convert(msstats, sdrf, tmp_path / "output")


def test_conflicting_feature_channel_intensity_is_rejected(tmp_path):
    """A Feature/channel key cannot silently select one of two intensities."""
    sdrf = tmp_path / "test.sdrf.tsv"
    msstats = tmp_path / "test.csv"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    base = {
        "ProteinName": "P1",
        "PeptideSequence": "PEPTIDEK",
        "Charge": 2,
        "Run": "run1",
        "Reference": "run1.mzML",
    }
    pd.DataFrame([{**base, "Intensity": 100.0}, {**base, "Intensity": 101.0}]).to_csv(msstats, index=False)

    with pytest.raises(ValueError, match="conflicting intensity values"):
        _convert(msstats, sdrf, tmp_path / "output")


def test_cli_quantms_msstats(tmp_path):
    """The public CLI exposes and runs the QuantMS MSstats converter."""
    sdrf = tmp_path / "test.sdrf.tsv"
    msstats = tmp_path / "test.csv"
    output = tmp_path / "output"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    pd.DataFrame(
        [
            {
                "ProteinName": "P1",
                "PeptideSequence": "PEPTIDEK",
                "Charge": 2,
                "Run": "run1",
                "Intensity": 100.0,
            }
        ]
    ).to_csv(msstats, index=False)

    result = CliRunner().invoke(
        qpx_main,
        [
            "convert",
            "quantms-msstats",
            "--msstats-file",
            str(msstats),
            "--sdrf-file",
            str(sdrf),
            "--output-folder",
            str(output),
            "--output-prefix",
            "cli",
            "--max-cpus",
            "24",
        ],
    )

    assert result.exit_code == 0, result.output
    assert (output / "cli.feature.parquet").exists()


def test_conversion_under_a_limit_too_low_says_what_it_needs(tmp_path, process_memory):
    """Under a --max-memory below the estimate of its peak, the conversion stops before it writes a view, saying what it needs."""
    sdrf = tmp_path / "test.sdrf.tsv"
    msstats = tmp_path / "test.csv"
    output = tmp_path / "output"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    pd.DataFrame([{"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "Charge": 2, "Run": "run1", "Intensity": 100.0}]).to_csv(
        msstats, index=False
    )

    result = CliRunner().invoke(
        qpx_main,
        [
            "convert",
            "quantms-msstats",
            "--msstats-file",
            str(msstats),
            "--sdrf-file",
            str(sdrf),
            "--output-folder",
            str(output),
            "--max-memory",
            "300MB",
        ],
    )

    assert result.exit_code == 1
    assert re.search(r"--max-memory 300MB is too low: this input needs about \d+MB$", result.output.strip())
    assert not list(output.iterdir())


def test_a_gzipped_table_needs_what_the_table_needs(tmp_path, process_memory):
    """The estimate reads a gzipped table decompressed, as the conversion loads it."""
    sdrf = tmp_path / "test.sdrf.tsv"
    _write_sdrf(sdrf, {"run1.mzML": ["label free sample"]})
    rows = pd.DataFrame(
        {"ProteinName": "P1", "PeptideSequence": "PEPTIDEK", "Charge": 2, "Run": "run1", "Intensity": range(100_000)}
    )
    needs = []
    for msstats in (tmp_path / "test.csv", tmp_path / "test.csv.gz"):
        rows.to_csv(msstats, index=False)
        result = CliRunner().invoke(
            qpx_main,
            [
                "convert",
                "quantms-msstats",
                "--msstats-file",
                str(msstats),
                "--sdrf-file",
                str(sdrf),
                "--output-folder",
                str(tmp_path / msstats.name.replace(".", "_")),
                "--max-memory",
                "300MB",
            ],
        )
        assert result.exit_code == 1
        needs.append(re.search(r"this input needs about (\d+)MB$", result.output.strip()).group(1))
    assert needs[0] == needs[1]
