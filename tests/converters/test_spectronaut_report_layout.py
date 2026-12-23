"""Spectronaut pivot and labelled reports, and the columns the feature view maps from the long layout."""

from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from qpx.converters.mappings import get_field_mappings
from qpx.converters.spectronaut.converter import SpectronautConverter
from qpx.converters.spectronaut.feature_adapter import _CV_MAPPINGS, _SCORE_MAPPINGS
from qpx.converters.spectronaut.fragments import FRAGMENT_NUMBERS
from qpx.converters.spectronaut.report_layout import channel_labels, long_columns, melted_report_sql, pivot_columns
from tests.conftest import read_view_table

_REPORT = Path(__file__).parents[1] / "examples" / "spectronaut" / "small" / "spectronaut_report.tsv"
_RUNS = ("runA.raw", "runB.raw")


def _pivot_report(path, metric_values, runs=_RUNS):
    """A pivot report of one precursor, as Spectronaut exports it; *metric_values* maps a metric to its per-run values."""
    row = {
        "PG.ProteinAccessions": "P12345;P67890",
        "PG.Genes": "GENE1",
        "PEP.StrippedSequence": "PEPTIDEK",
        "EG.PrecursorId": "_PEPTIDEM[Oxidation (M)]K_.3",
        "EG.ModifiedSequence": "_PEPTIDEM[Oxidation (M)]K_",
    }
    for metric, values in metric_values.items():
        for number, (run, value) in enumerate(zip(runs, values), start=1):
            row[f"[{number}] {run}.{metric}"] = value
    pd.DataFrame([row]).to_csv(path, sep="\t", index=False)
    return path


def _features(tmp_path, report, sdrf=None):
    converter = SpectronautConverter(report_path=str(report), sdrf_path=sdrf)
    converter.convert_features(output_folder=str(tmp_path), output_prefix="sn")
    return pq.read_table(tmp_path / "sn.feature.parquet").to_pylist()


def _sdrf(tmp_path, labels):
    path = tmp_path / "sdrf.tsv"
    pd.DataFrame({"comment[label]": labels}).to_csv(path, sep="\t", index=False)
    return str(path)


def test_run_names_that_look_like_numbers_stay_text(tmp_path):
    """Runs of PXD028158 are named 10E1 and 11E1, which are not the numbers 100 and 110."""
    table = pd.read_csv(_REPORT, sep="\t", dtype=str)
    names = dict(zip(table["R.FileName"].unique(), ("10E1", "11E1")))
    table["R.FileName"] = table["R.FileName"].map(names)
    table.to_csv(tmp_path / "report.tsv", sep="\t", index=False)
    assert {row["run_file_name"] for row in _features(tmp_path, tmp_path / "report.tsv")} == {"10E1", "11E1"}


def test_a_run_that_the_sdrf_names_with_an_extension_keeps_it_in_every_view(tmp_path):
    """The files of PXD077257 end in .raw.raw, and a report without extensions names their runs with one .raw."""
    table = pd.read_csv(_REPORT, sep="\t", dtype=str)
    names = dict(zip(table["R.FileName"].unique(), ("A.raw", "B.raw")))
    table["R.FileName"] = table["R.FileName"].map(names)
    table.to_csv(tmp_path / "report.tsv", sep="\t", index=False)
    sdrf = tmp_path / "sdrf.tsv"
    sdrf.write_text(
        "source name\tcomment[data file]\tcomment[label]\nS1\tA.raw.raw\tlabel free sample\nS2\tB.raw\tlabel free sample\n"
    )
    converter = SpectronautConverter(report_path=str(tmp_path / "report.tsv"), sdrf_path=str(sdrf))
    converter.convert_features(output_folder=str(tmp_path), output_prefix="sn", fragments=True)
    converter.convert_pg(output_folder=str(tmp_path), output_prefix="sn")
    runs = {
        view: {run for value in pq.read_table(tmp_path / f"sn.{view}.parquet")[column].to_pylist() for run in value}
        if view == "pg"
        else set(pq.read_table(tmp_path / f"sn.{view}.parquet")[column].to_pylist())
        for view, column in (("feature", "run_file_name"), ("pg", "grouped_runs"), ("fragment", "run_file_name"))
    }
    assert runs == {view: {"A.raw", "B"} for view in runs}


def test_the_columns_of_a_pivot_report_name_files(tmp_path):
    """A.wiff is that of the run A, also beside a run A.wiff, of the file A.wiff.dia (PXD054417)."""
    report = _pivot_report(tmp_path / "pivot.tsv", {"FG.Quantity": ["1.5", "2.5"]}, runs=("A.wiff", "B.wiff"))
    sdrf = tmp_path / "sdrf.tsv"
    files = ("A.wiff", "A.wiff.dia", "B.wiff", "B.wiff.dia")
    sdrf.write_text("source name\tcomment[data file]\n" + "".join(f"S\t{file}\n" for file in files))
    assert {row["run_file_name"] for row in _features(tmp_path, report, str(sdrf))} == {"A", "B"}


def test_pivot_channels_melt_to_one_feature_per_run_with_labels(tmp_path):
    report = _pivot_report(
        tmp_path / "pivot.tsv",
        {"EG.Channel1Quantity": ["1000.5", "Filtered"], "EG.Channel2Quantity": ["2000.5", "3000.5"]},
    )

    features = {row["run_file_name"]: row for row in _features(tmp_path, report)}

    assert set(features) == {"runA", "runB"}
    assert features["runA"]["charge"] == 3
    assert features["runA"]["peptidoform"] == "PEPTIDEM[UNIMOD:35]K"
    assert features["runA"]["intensities"] == [
        {"label": "SILAC light", "intensity": 1000.5},
        {"label": "SILAC heavy", "intensity": 2000.5},
    ]
    assert features["runB"]["intensities"] == [
        {"label": "SILAC light", "intensity": None},
        {"label": "SILAC heavy", "intensity": 3000.5},
    ]
    assert [p["accession"] for p in features["runA"]["pg_accessions"]] == ["P12345", "P67890"]


def test_pivot_drops_a_run_where_the_precursor_was_not_quantified(tmp_path):
    report = _pivot_report(
        tmp_path / "pivot.tsv",
        {"EG.Channel1Quantity": ["1000.5", "Filtered"], "EG.Channel2Quantity": ["2000.5", "Filtered"]},
    )

    assert [row["run_file_name"] for row in _features(tmp_path, report)] == ["runA"]


def test_label_free_pivot_reads_comma_decimals(tmp_path):
    report = _pivot_report(tmp_path / "pivot.tsv", {"FG.Quantity": ["1000,5", "NaN"]})

    features = _features(tmp_path, report)

    assert [(row["run_file_name"], row["intensities"]) for row in features] == [("runA", [{"label": "LFQ", "intensity": 1000.5}])]


# The fields the converter maps from columns of text, truth values and whole numbers.
_NO_DECIMALS = {
    "sequence", "modified_sequence", "run_file_name", "pg_accessions", "pg_protein_accessions", "pg_names", "gg_names",
    "gg_accessions", "charge", "missed_cleavages", "is_decoy", "is_proteotypic", "is_imputed",
}  # fmt: skip


def _converted_views(folder, report):
    converter = SpectronautConverter(report_path=str(report))
    converter.convert_features(output_folder=str(folder), output_prefix="sn")
    converter.convert_pg(output_folder=str(folder), output_prefix="sn")
    return [pq.read_table(folder / f"sn.{view}.parquet").to_pylist() for view in ("feature", "pg")]


@pytest.mark.parametrize("per_run", [True, False])
def test_a_pivot_report_reads_decimal_commas_as_points(tmp_path, per_run):
    """In every column of numbers that the converter reads, one per run or one for all of them, and in no text."""
    fields = [item for view in ("feature", "pg") for item in get_field_mappings("spectronaut", view).items()]
    numbers = {column for field, columns in fields if field not in _NO_DECIMALS for column in columns}
    numbers |= {column for column, *_ in (*_SCORE_MAPPINGS, *_CV_MAPPINGS)}
    values = {column: f"0,{number}25" for number, column in enumerate(sorted(numbers), start=1)}
    metrics = {column for column in numbers if per_run or column.endswith("Quantity")}
    report = _pivot_report(tmp_path / "comma.tsv", {column: [values[column]] for column in metrics})
    table = pd.read_csv(report, sep="\t", dtype=str)
    table = table.assign(**{column: values[column] for column in numbers - metrics}, **{"PG.ProteinGroups": "P12345"})
    table.assign(**{"PG.Genes": "005,12"}).to_csv(report, sep="\t", index=False)
    point = table.replace(",", ".", regex=True).assign(**{"PG.Genes": "005,12"})
    point.to_csv(tmp_path / "point.tsv", sep="\t", index=False)

    [feature], [group] = views = _converted_views(tmp_path, report)

    assert views == _converted_views(tmp_path, tmp_path / "point.tsv")
    assert feature["gg_names"] == group["gg_names"] == ["005,12"]
    assert group["intensity"] == pytest.approx(float(values["PG.Quantity"].replace(",", ".")))


def test_the_numbers_of_a_parquet_pivot_report_are_not_read_as_text(tmp_path):
    """As text, a 32-bit number such as 0.1 becomes another 64-bit one."""
    score = pa.array([0.1], pa.float32())
    report = pa.table({"PG.ProteinGroups": ["P12345"], "PG.Qvalue": score, "[1] runA.raw.PG.Quantity": [5.5]})
    pq.write_table(report, tmp_path / "report.parquet")
    SpectronautConverter(report_path=str(tmp_path / "report.parquet")).convert_pg(output_folder=str(tmp_path), output_prefix="sn")
    [group] = pq.read_table(tmp_path / "sn.pg.parquet").to_pylist()
    assert group["global_qvalue"] == score[0].as_py()


def test_a_report_without_the_precursor_q_value_can_have_decimal_commas(tmp_path):
    """As one of proteins alone, which has no precursors."""
    table = pd.read_csv(_REPORT, sep="\t", dtype=str)
    expected = [row["intensities"] for row in _features(tmp_path, _REPORT)]
    table.drop(columns="EG.Qvalue").to_csv(tmp_path / "report.tsv", sep="\t", index=False)
    assert [row["intensities"] for row in _features(tmp_path, tmp_path / "report.tsv")] == expected


@pytest.mark.parametrize("number", ["0,0015", '"0,0015"', "1,5E-03", " 0,0015", ",0015"])
def test_the_first_number_with_decimals_tells_the_separator_of_a_report(tmp_path, number):
    """Whichever column it is in, and however late it comes: a protein can be missing from many runs."""
    columns = "PG.Genes\tPG.Quantity\tPG.Qvalue\tR.FileName\tPG.ProteinGroups\n"
    # Split at every tab, the quoted gene would have 1.5" for a quantity.
    rows = '"GENE\t1.5"\tNaN\t0\trunA\tP1\n' * 30 + f"GENE\t100\t{number}\trunB\tP1\n"
    (tmp_path / "report.tsv").write_text(columns + rows, encoding="utf-8")
    SpectronautConverter(report_path=str(tmp_path / "report.tsv")).convert_pg(output_folder=str(tmp_path), output_prefix="sn")
    groups = pq.read_table(tmp_path / "sn.pg.parquet").to_pylist()
    assert [(row["intensity"], row["global_qvalue"]) for row in groups] == [(None, 0.0), (100.0, 0.0015)]


@pytest.mark.parametrize("columns", ["R.FileName\t PG.Quantity", "PG.Organisms\t [1] runA.raw.PG.Quantity"])
def test_a_byte_order_mark_and_spaces_are_no_part_of_a_column_name(tmp_path, columns):
    """DuckDB names the columns without them."""
    report = f"\ufeffPG.Qvalue\tPG.ProteinGroups \t{columns}\n0,25\tP1\trunA\t10,5\n"
    (tmp_path / "report.tsv").write_text(report, encoding="utf-8")
    SpectronautConverter(report_path=str(tmp_path / "report.tsv")).convert_pg(output_folder=str(tmp_path), output_prefix="sn")
    [group] = pq.read_table(tmp_path / "sn.pg.parquet").to_pylist()
    assert (group["pg_accessions"], group["intensity"], group["global_qvalue"]) == (["P1"], 10.5, 0.25)


@pytest.mark.parametrize("quantity", ["PG.Quantity", "[1] runA.raw.PG.Quantity"])
def test_the_groups_and_genes_of_a_custom_fasta_stay_text(tmp_path, quantity):
    """As numbers with a decimal comma, the groups 1,2 and 1,20 would be one."""
    names = [("1,2", "5,12"), ("1,20", "05,12")]
    table = pd.DataFrame(names, columns=["PG.ProteinGroups", "PG.Genes"]).assign(**{"PG.Qvalue": "0,5", quantity: "10"})
    if quantity == "PG.Quantity":
        table["R.FileName"] = "runA"
    table.to_csv(tmp_path / "report.tsv", sep="\t", index=False)
    SpectronautConverter(report_path=str(tmp_path / "report.tsv")).convert_pg(output_folder=str(tmp_path), output_prefix="sn")
    groups = pq.read_table(tmp_path / "sn.pg.parquet").to_pylist()
    assert [(*row["pg_accessions"], *row["gg_names"]) for row in groups] == names


@pytest.mark.parametrize("quantity", ["FG.Quantity", "[1] runA.raw.FG.Quantity"])
def test_the_numbers_of_fragments_can_have_decimal_commas(tmp_path, quantity):
    """Also where no other number of the report has decimals, not even an m/z."""
    names = ["R.FileName", "PG.ProteinGroups", "PEP.StrippedSequence", "EG.ModifiedSequence", "FG.Charge", "F.FrgIon"]
    columns = sorted(FRAGMENT_NUMBERS - {"F.TheoreticalMz", "F.MeasuredMz"})
    numbers = {column: f"{number},25" for number, column in enumerate(columns, start=1)}
    table = pd.read_csv(_REPORT, sep="\t", dtype=str, nrows=1)[names].assign(**{quantity: "10"}, **numbers)
    if quantity != "FG.Quantity":
        table = table.drop(columns="R.FileName")
    fragments = []
    for report in (table, table.replace(",", ".", regex=True)):
        report.to_csv(tmp_path / "report.tsv", sep="\t", index=False)
        converter = SpectronautConverter(report_path=str(tmp_path / "report.tsv"))
        converter.convert_features(output_folder=str(tmp_path), output_prefix="sn", fragments=True)
        fragments += pq.read_table(tmp_path / "sn.fragment.parquet").to_pylist()
    comma, point = fragments
    assert comma == point
    assert comma["intensity"] == float(numbers["F.PeakArea"].replace(",", "."))
    assert None not in comma["additional_scores"].values()


def test_every_fragment_has_its_feature(tmp_path):
    """Those of a precursor without a protein group, or not below the q-value threshold, are left out as it is."""
    table = pd.read_csv(_REPORT, sep="\t", dtype=str)
    table.loc[table["PEP.StrippedSequence"] == table["PEP.StrippedSequence"][0], "PG.ProteinGroups"] = None
    table.to_csv(tmp_path / "report.tsv", sep="\t", index=False)
    converter = SpectronautConverter(report_path=str(tmp_path / "report.tsv"))
    ids = []
    for threshold in (None, 1e-5):
        converter.convert_features(threshold, output_folder=str(tmp_path), output_prefix="sn", fragments=True)
        views = [pq.read_table(tmp_path / f"sn.{view}.parquet", columns=["feature_id"]) for view in ("feature", "fragment")]
        features, fragments = (set(view.column("feature_id").to_pylist()) for view in views)
        assert fragments == features
        ids.append(features)
    assert ids[0] > ids[1] > set()


def test_channels_take_the_sdrf_labels_lightest_first(tmp_path):
    report = _pivot_report(
        tmp_path / "pivot.tsv",
        {"EG.Channel1Quantity": ["1.5", "1.5"], "EG.Channel2Quantity": ["2.5", "2.5"], "EG.Channel3Quantity": ["3.5", "3.5"]},
    )
    sdrf = _sdrf(tmp_path, ["SILAC heavy", "SILAC light", "SILAC medium"])

    feature = _features(tmp_path, report, sdrf)[0]

    assert [entry["label"] for entry in feature["intensities"]] == ["SILAC light", "SILAC medium", "SILAC heavy"]


def test_an_sdrf_that_disagrees_with_the_channels_raises():
    with pytest.raises(ValueError, match="3 quantity channels"):
        channel_labels([1, 2, 3], {"SILAC light", "SILAC heavy"})
    with pytest.raises(ValueError, match="2 quantity channels"):
        channel_labels([1, 2], {"label free sample"})


def test_labels_without_an_sdrf():
    assert channel_labels([1], None) == {1: "LFQ"}
    assert channel_labels([1, 2], None) == {1: "SILAC light", 2: "SILAC heavy"}
    assert channel_labels([1, 2, 3], None) == {1: "SILAC light", 2: "SILAC medium", 3: "SILAC heavy"}
    with pytest.raises(ValueError, match="pass an SDRF"):
        channel_labels([1, 2, 3, 4], None)


def test_long_labelled_report_maps_channels_and_has_no_channel_free_quantities(tmp_path):
    report = pd.read_csv(_REPORT, sep="\t", nrows=1, low_memory=False, decimal=",")
    report["EG.Channel1Quantity"] = 11.5
    report["EG.Channel2Quantity"] = 22.5
    path = tmp_path / "report.tsv"
    report.to_csv(path, sep="\t", index=False)

    feature = _features(tmp_path, path)[0]

    assert feature["intensities"] == [
        {"label": "SILAC light", "intensity": 11.5},
        {"label": "SILAC heavy", "intensity": 22.5},
    ]
    assert feature["additional_intensities"] is None


def test_labelled_report_has_no_pg_view_and_protein_pivot_no_feature_view(tmp_path):
    labelled = _pivot_report(
        tmp_path / "labelled.tsv", {"EG.Channel1Quantity": ["1.5", "2.5"], "EG.Channel2Quantity": ["3.5", "4.5"]}
    )
    assert SpectronautConverter(report_path=str(labelled)).available_views() == ["feature"]

    protein = tmp_path / "protein.tsv"
    pd.DataFrame([{"PG.ProteinGroups": "P12345", "PG.Genes": "GENE1", "[1] runA.raw.PG.Quantity": "12.5"}]).to_csv(
        protein, sep="\t", index=False
    )
    converter = SpectronautConverter(report_path=str(protein))
    assert converter.available_views() == ["pg"]
    converter.convert_pg(output_folder=str(tmp_path), output_prefix="sn")
    row = pq.read_table(tmp_path / "sn.pg.parquet").to_pylist()[0]
    assert row["grouped_runs"] == ["runA"]
    assert (row["label"], row["intensity"]) == ("LFQ", 12.5)
    assert row["peptides"] == [] and row["peptide_counts"] is None


def test_report_without_required_columns_raises_a_clear_error(tmp_path):
    path = tmp_path / "report.tsv"
    pd.DataFrame([{"PEP.StrippedSequence": "PEPTIDEK", "R.FileName": "run"}]).to_csv(path, sep="\t", index=False)

    converter = SpectronautConverter(report_path=str(path))
    with pytest.raises(ValueError, match="charge.*pg_accessions"):
        converter.convert_features(output_folder=str(tmp_path), output_prefix="sn")
    with pytest.raises(ValueError, match="not a convertible Spectronaut report"):
        converter.available_views()


def test_feature_view_maps_measured_mz_rt_bounds_and_ion_mobility(tmp_path):
    report = pd.read_csv(_REPORT, sep="\t", nrows=1, low_memory=False, decimal=",")
    report["EG.StartRT"] = 10.0
    report["EG.EndRT"] = 11.0
    report["FG.ApexIonMobility"] = 0.85
    path = tmp_path / "report.tsv"
    report.to_csv(path, sep="\t", index=False)

    feature = _features(tmp_path, path)[0]

    assert feature["observed_mz"] == pytest.approx(float(report["FG.PrecMzCalibrated"].iloc[0]))
    assert feature["observed_mz"] != pytest.approx(feature["calculated_mz"], abs=1e-3)
    assert (feature["rt_start"], feature["rt_stop"]) == (600.0, 660.0)
    assert feature["ion_mobility"] == pytest.approx(0.85)
    names = [e["intensity_name"] for entry in feature["additional_intensities"] for e in entry["intensities"]]
    assert names == ["pg_quantity"]


def test_empirical_irt_is_only_the_irt_column(tmp_path):
    """EG.iRTEmpirical fills feature.irt and is not repeated in cv_params (#377)."""
    report = pd.read_csv(_REPORT, sep="\t", nrows=1, low_memory=False, decimal=",")
    path = tmp_path / "report.tsv"
    report.to_csv(path, sep="\t", index=False)

    _features(tmp_path, path)
    feature = read_view_table(tmp_path / "sn.feature.parquet").to_pylist()[0]

    assert feature["irt"] == pytest.approx(float(report["EG.iRTEmpirical"].iloc[0]))
    assert [entry["cv_name"] for entry in feature["cv_params"]] == ["predicted_irt"]


def test_a_zero_ion_mobility_is_no_measurement(tmp_path):
    report = pd.read_csv(_REPORT, sep="\t", nrows=1, low_memory=False, decimal=",")
    report["FG.ApexIonMobility"] = 0.0
    path = tmp_path / "report.tsv"
    report.to_csv(path, sep="\t", index=False)

    assert _features(tmp_path, path)[0]["ion_mobility"] is None


def test_pivot_parsing_keeps_dots_in_run_names():
    columns = ["EG.PrecursorId", "[1] a.b.raw.EG.Channel1Quantity", "[2] c.raw.EG.TotalQuantity (Settings)"]

    assert pivot_columns(columns) == {
        "a.b.raw": {"EG.Channel1Quantity": columns[1]},
        "c.raw": {"EG.TotalQuantity (Settings)": columns[2]},
    }
    assert long_columns(columns) == {
        "EG.PrecursorId", "FG.Charge", "R.FileName", "EG.Channel1Quantity", "EG.TotalQuantity (Settings)",
    }  # fmt: skip
    assert "report_pivot" in melted_report_sql(columns, "report_pivot")


def test_unique_needs_a_one_protein_group_even_for_a_proteotypic_peptide(tmp_path):
    """Spectronaut's proteotypic flag alone says nothing about the size of the group."""
    report = pd.read_csv(_REPORT, sep="\t", nrows=1, low_memory=False, decimal=",")
    report["PEP.IsProteotypic"] = True
    results = {}
    for name, group in (("single", "P12345"), ("several", "P12345;P67890")):
        report["PG.ProteinAccessions"] = report["PG.ProteinGroups"] = group
        path = tmp_path / f"{name}.tsv"
        report.to_csv(path, sep="\t", index=False)
        out = tmp_path / name
        out.mkdir()
        results[name] = _features(out, path)[0]["unique"]

    assert results == {"single": True, "several": False}


@pytest.mark.parametrize("flag", ["dropped", "empty"])
def test_without_the_proteotypic_flag_a_one_protein_group_leaves_unique_unknown(tmp_path, flag):
    """The report does not list the proteins a peptide maps to; only a group of several proteins decides it."""
    report = pd.read_csv(_REPORT, sep="\t", nrows=1, low_memory=False, decimal=",")
    report = report.drop(columns="PEP.IsProteotypic") if flag == "dropped" else report.assign(**{"PEP.IsProteotypic": None})
    results = {}
    for name, group in (("single", "P12345"), ("several", "P12345;P67890")):
        report["PG.ProteinAccessions"] = report["PG.ProteinGroups"] = group
        path = tmp_path / f"{name}.tsv"
        report.to_csv(path, sep="\t", index=False)
        out = tmp_path / name
        out.mkdir()
        results[name] = _features(out, path)[0]["unique"]

    assert results == {"single": None, "several": False}


@pytest.mark.parametrize(
    ("flags", "expected"),
    [
        ((True, True), {"unique_sequences": 2, "total_sequences": 2}),
        ((True, False), None),
        ((True, None), None),
        (None, None),
    ],
)
def test_pg_counts_specific_peptides_only_when_every_peptide_is_proteotypic(tmp_path, flags, expected):
    """A peptide that is not proteotypic may still map to members of its group alone, so the group's count of
    specific peptides is unknown unless every peptide of the group is proteotypic."""
    report = pd.read_csv(_REPORT, sep="\t", nrows=2, low_memory=False, decimal=",")
    report["PG.ProteinAccessions"] = report["PG.ProteinGroups"] = "P12345;P67890"
    report["R.FileName"] = report["R.FileName"].iloc[0]
    report["PEP.StrippedSequence"] = ["PEPTIDEAK", "PEPTIDEBK"]
    report = report.drop(columns="PEP.IsProteotypic") if flags is None else report.assign(**{"PEP.IsProteotypic": list(flags)})
    path = tmp_path / "report.tsv"
    report.to_csv(path, sep="\t", index=False)
    SpectronautConverter(report_path=str(path)).convert_pg(output_folder=str(tmp_path), output_prefix="sn")
    (row,) = pq.read_table(tmp_path / "sn.pg.parquet").to_pylist()
    assert row["peptide_counts"] == expected
