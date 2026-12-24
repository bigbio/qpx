"""``qpxc migrate`` gives a feature or PSM the measured m/z where an older QPX wrote another one."""

import json

import pyarrow.parquet as pq
import pytest

import qpx
from qpx.transforms.migrate import _PRODUCER_FEATURE_COMPOSITES, migrate_dataset
from qpx.writers import FeatureWriter, OntologyWriter, PsmWriter
from tests.conftest import make_feature_record, make_psm_record

# 500 at 10 ppm, as float32.
MZ, MEASURED = 500.0, pytest.approx(500.005, abs=2e-5)
DIANN_1_3_COMPOSITE = ("peptidoform", "charge", "run_file_name")
WINDOW = {"observed_mz": 512.5, "mass_error_ppm": 25000.0}
MULTIPLET = [{"label": "TMT126", "mz": 504.0, "rt": 120.5, "qvalue": None, "evidence": None}]


def _write_view(folder, creator, rows, view="feature", name="exp", composite=None, footer=None):
    """A file of *rows*, each given by the fields in which it is not a row of the theoretical m/z without an error."""
    writer_class, record = {"feature": (FeatureWriter, make_feature_record), "psm": (PsmWriter, make_psm_record)}[view]
    if view == "feature" and composite is None:
        composite = _PRODUCER_FEATURE_COMPOSITES.get(creator)
    folder.mkdir(exist_ok=True)
    with writer_class(folder / f"{name}.{view}.parquet", creator=creator, identity_composite=composite) as writer:
        writer.add_footer_metadata(footer or {})
        values = {"observed_mz": MZ, "calculated_mz": MZ, "mass_error_ppm": None}
        writer.write_batch(
            [{**record(charge=number, scan=[number]), **values, **fields} for number, fields in enumerate(rows, 1)]
        )
    return folder


def _write_ontology(folder, *mz_columns, name="exp"):
    """An ontology file that names the source of the observed_mz of features, None for one that names no column."""
    rows = [
        {"field_name": "observed_mz", "view": "feature", "source_column_name": column, "source_tool": "x"}
        for column in mz_columns
    ]
    with OntologyWriter(folder / f"{name}.ontology.parquet") as writer:
        writer.write_batch(rows or [{"field_name": "charge", "view": "feature", "source_tool": "x"}])
    return folder


def _rows(folder, view="feature", name="exp"):
    return pq.read_table(folder / f"{name}.{view}.parquet").to_pylist()


def _migrated(source, view="feature", name="exp"):
    """The rows of *source* once migrated, which a second migration leaves as they are."""
    first, second = source.with_name("migrated"), source.with_name("again")
    migrate_dataset(source, first)
    migrate_dataset(first, second)
    rows = _rows(first, view, name)
    assert _rows(second, view, name) == rows
    return rows


@pytest.mark.parametrize("view", ["feature", "psm"])
@pytest.mark.parametrize(
    ("fields", "expected"),
    [
        ({"mass_error_ppm": 10.0}, (MEASURED, 10.0)),
        ({}, (None, None)),
        # As QPX 1.4.0 wrote them, the error is the one between the two.
        ({"observed_mz": 500.005, "mass_error_ppm": 10.0}, (MEASURED, 10.0)),
        ({"observed_mz": 500.00003, "mass_error_ppm": 0.2}, (pytest.approx(500.00003, abs=2e-5), pytest.approx(0.2))),
        ({"observed_mz": 500.005, "calculated_mz": None}, (MEASURED, None)),
        # One float32 step apart: from the lower one, the m/z would still be off the error, and corrected again.
        (
            {"observed_mz": 511.99994, "calculated_mz": 512.0, "mass_error_ppm": 0.27},
            (pytest.approx(512.00014, abs=4e-5), pytest.approx(0.27)),
        ),
    ],
)
def test_a_maxquant_mz_follows_its_mass_error(tmp_path, view, fields, expected):
    (row,) = _migrated(_write_view(tmp_path / "old", "maxquant", [fields], view), view)
    assert (row["observed_mz"], row["mass_error_ppm"]) == expected


# The error of isobaric labels in the twelve bits that a relayout leaves, and in more.
ROUNDED, EXACT = 710144.0, 710123.5


@pytest.mark.parametrize("view", ["feature", "psm"])
@pytest.mark.parametrize(
    ("other", "options", "restored"),
    [
        # A relayout rounds every row of a file, so a run that has a longer value was not rounded.
        ({"mass_error_ppm": EXACT}, {}, True),
        ({"mass_error_ppm": EXACT, "run_file_name": "run_02"}, {}, False),
        ({"mass_error_ppm": 10.0}, {}, False),
        ({"mass_error_ppm": 10.0, "rt": 100.001}, {}, True),
        ({"mass_error_ppm": 10.0, "rt": 100.001}, {"composite": ("run_file_name", "scan", "rt")}, False),
        # QPX 1.4.0 was the first to round, and states the columns in the footer until another command writes the rows.
        ({"mass_error_ppm": 10.0}, {"footer": {b"qpx_version": b"1.2"}}, True),
        ({"mass_error_ppm": 10.0}, {"footer": {b"qpx.mantissa_bits": json.dumps({"rt": 16}).encode()}}, True),
        ({"rt": 100.001}, {"footer": {b"qpx.mantissa_bits": json.dumps({"mass_error_ppm": 12}).encode()}}, False),
    ],
)
def test_a_rounded_error_with_the_mass_of_labels_gives_no_mz(tmp_path, view, other, options, restored):
    """Rounding moves the m/z by up to 0.01 % of the error, here 87 ppm."""
    row, _ = _migrated(_write_view(tmp_path / "old", "maxquant", [{"mass_error_ppm": ROUNDED}, other], view, **options), view)
    expected = (pytest.approx(MZ * 1.710144), ROUNDED) if restored else (None, None)
    assert (row["observed_mz"], row["mass_error_ppm"]) == expected


# A doubly charged peptide with two TMT labels, 229.162932 Da each: its m/z, and the one measured at 10 ppm.
LABELLED, LABELLED_MZ = "[UNIMOD:737]-PEPTIDEK[UNIMOD:737]", 693.89766
LABELLED_MEASURED = LABELLED_MZ * (1 + 10e-6)


@pytest.mark.parametrize(
    ("peptidoform", "observed", "expected"),
    [
        (LABELLED, LABELLED_MEASURED + 229.162932, LABELLED_MEASURED),
        (LABELLED, LABELLED_MEASURED, LABELLED_MEASURED),
        # The mass of a modification that the peptidoform lacks is no label's.
        ("PEPTIDEK", LABELLED_MEASURED + 28.5107, LABELLED_MEASURED + 28.5107),
    ],
)
def test_a_maxquant_psm_counts_its_isobaric_labels_once(tmp_path, peptidoform, observed, expected):
    """QPX 1.4.0 added the mass error, which holds the mass of the labels, to the m/z that has it already."""
    fields = {
        "sequence": "PEPTIDEK",
        "peptidoform": peptidoform,
        "charge": 2,
        "calculated_mz": LABELLED_MZ,
        "observed_mz": observed,
        "mass_error_ppm": 1e6 * (observed / LABELLED_MZ - 1),
    }
    (row,) = _migrated(_write_view(tmp_path / "old", "maxquant", [fields], "psm"), "psm")

    assert row["observed_mz"] == pytest.approx(expected, abs=5e-5)
    assert row["mass_error_ppm"] == pytest.approx(1e6 * (expected / LABELLED_MZ - 1), abs=0.15)


def _intensities(*names, mz=500.005):
    return [{"label": "LFQ", "intensities": [{"intensity_name": name, "intensity_value": mz} for name in names]}]


def _qvalue(value=0.004):
    return [{"score_name": "qvalue", "score_value": value, "higher_better": False}]


@pytest.mark.parametrize(
    ("fields", "expected", "names"),
    [
        ({"additional_intensities": _intensities("pg_quantity", "precmz_calibrated")}, MEASURED, ["pg_quantity"]),
        ({"additional_intensities": _intensities("precmz_calibrated")}, MEASURED, None),
        # As a relayout rounded it, by 0.01 %.
        ({"additional_intensities": _intensities("precmz_calibrated", mz=500.0625)}, None, None),
        ({}, MZ, None),
    ],
)
def test_a_spectronaut_mz_is_the_calibrated_one(tmp_path, fields, expected, names):
    (row,) = _migrated(_write_view(tmp_path / "old", "spectronaut", [{"additional_intensities": None, **fields}]))
    entries = row["additional_intensities"]
    assert row["observed_mz"] == expected
    assert (entries and [item["intensity_name"] for item in entries[0]["intensities"]]) == names


@pytest.mark.parametrize(
    ("column", "scores", "expected"),
    [
        # A report without FG.PrecMzCalibrated: its theoretical column is in the ontology view only.
        ("FG.PrecMz", None, None),
        ("FG.PrecMz;m/z", None, None),
        # Of a merge with a dataset of QPX 1.4.0, which no longer writes the score.
        ("FG.PrecMz;FG.PrecMzCalibrated", _qvalue(), None),
        ("FG.PrecMz;FG.PrecMzCalibrated", None, MZ),
        ("FG.PrecMzCalibrated", None, MZ),
    ],
)
def test_the_ontology_tells_the_theoretical_mz_of_spectronaut(tmp_path, column, scores, expected):
    source = _write_view(tmp_path / "old", "spectronaut", [{"additional_scores": scores}])
    (row,) = _migrated(_write_ontology(source, column))
    assert row["observed_mz"] == expected
    assert (row["additional_scores"], row["precursor_qvalue"]) == (None, scores and pytest.approx(0.004))


def test_a_file_follows_the_ontology_of_its_own_dataset(tmp_path):
    """Two datasets of one folder, one of them in the numbered files of a merge."""
    folder = tmp_path / "old"
    for name in ("first-1", "first-2", "second"):
        _write_view(folder, "spectronaut", [{}], name=name)
    _write_ontology(folder, "FG.PrecMz", name="first")
    _write_ontology(folder, "FG.PrecMzCalibrated", name="second")
    migrate_dataset(folder, tmp_path / "new")
    values = {name: _rows(tmp_path / "new", name=name)[0]["observed_mz"] for name in ("first-1", "first-2", "second")}
    assert values == {"first-1": None, "first-2": None, "second": MZ}


@pytest.mark.parametrize("composite", [DIANN_1_3_COMPOSITE, None])
@pytest.mark.parametrize(
    ("columns", "rows", "expected"),
    [
        (["Precursor.Mz"], [{"mass_error_ppm": 0.01}], [(None, None)]),
        # Since QPX 1.4.0 the m/z is computed of two report columns, and the ontology view names neither.
        ([None], [{"mass_error_ppm": 0.0}], [(MZ, 0.0)]),
        # Without that ontology row the values tell: hardly any measured m/z is the calculated one.
        ([], [{}, {}, {"observed_mz": 500.005, "mass_error_ppm": 10.0}], [(None, None)] * 3),
        ([], [{}, {"observed_mz": 500.005}, {"observed_mz": None}], [(MZ, None), (MEASURED, None), (None, None)]),
        # The centre of an isolation window, which QPX 1.1.0 to 1.1.5 took where the report has no m/z.
        ([], [WINDOW, {"observed_mz": 500.005}, WINDOW], [(None, None)] * 3),
        # The migrate of QPX 1.4.0 added the row without a column.
        ([None], [WINDOW], [(None, None)]),
        # The m/z of a plexDIA multiplet that was not measured in its lightest channel.
        ([None], [{**WINDOW, "channel_details": MULTIPLET}], [(512.5, None)]),
        ([None], [{"observed_mz": 500.005, "mass_error_ppm": 10.0, "channel_details": MULTIPLET}], [(MEASURED, 10.0)]),
    ],
)
def test_a_diann_mz_is_not_the_theoretical_one(tmp_path, composite, columns, rows, expected):
    """QPX 1.4.0 changed the identity composite, but its migrate gave the new one to rows that it did not correct."""
    source = _write_ontology(_write_view(tmp_path / "old", "diann", rows, composite=composite), *columns)
    assert [(row["observed_mz"], row["mass_error_ppm"]) for row in _migrated(source)] == expected


@pytest.mark.parametrize(
    ("creator", "old", "new"),
    [
        ("diann", ({}, "Precursor.Mz"), ({"mass_error_ppm": 10.0}, None)),
        ("spectronaut", ({"additional_scores": _qvalue()}, "FG.PrecMz"), ({"precursor_qvalue": 0.004}, "FG.PrecMzCalibrated")),
    ],
)
@pytest.mark.parametrize("migrated_first", [False, True])
def test_a_merge_of_an_older_and_a_newer_dataset_keeps_the_measured_mz(tmp_path, creator, old, new, migrated_first):
    """The ontology view of the merge names the columns of both."""
    folders = []
    for run, (fields, column), mz in (("old", old, MZ), ("new", new, 500.005)):
        row = {**fields, "run_file_name": run, "observed_mz": mz}
        folder = _write_ontology(_write_view(tmp_path / run, creator, [row]), column)
        if migrated_first and run == "new":
            migrate_dataset(folder, tmp_path / "new_migrated")
            folder = tmp_path / "new_migrated"
        folders.append(folder)
    with qpx.DatasetCollection([qpx.open_dataset(str(folder)) for folder in folders]) as datasets:
        datasets.merge(tmp_path / "merged")
    assert {row["run_file_name"]: row["observed_mz"] for row in _migrated(tmp_path / "merged", name="merged")} == {
        "old": None,
        "new": MEASURED,
    }


LABEL_FREE = [{"label": "LFQ", "intensity": 1.0}]


@pytest.mark.parametrize(
    ("creator", "fields", "expected"),
    [
        # M/Z of combined_ion.tsv is theoretical. A PSM without an error can be the source of another one.
        ("fragpipe", {}, (None, None)),
        ("fragpipe", {"observed_mz": 500.005}, (MEASURED, None)),
        ("fragpipe", {"observed_mz": 500.005, "calculated_mz": None}, (MEASURED, None)),
        ("fragpipe", {"mass_error_ppm": 0.0}, (MZ, 0.0)),
        # OpenMS places a feature that it did not measure at the theoretical m/z, but not a multiplet.
        ("openms-consensus", {"mass_error_ppm": 0.0}, (None, None)),
        ("openms-consensus", {"mass_error_ppm": 0.0, "channel_details": MULTIPLET}, (MZ, 0.0)),
        ("openms-consensus", {"observed_mz": 500.005, "mass_error_ppm": 10.0}, (MEASURED, 10.0)),
        # QPX before 1.1.3 wrote no error. OpenMS measures an isobaric feature, some of them at the theoretical m/z.
        ("openms-consensus", {"intensities": LABEL_FREE}, (None, None)),
        ("openms-consensus", {"intensities": LABEL_FREE, "observed_mz": 500.005}, (MEASURED, None)),
        ("openms-consensus", {"intensities": [{"label": "TMT126", "intensity": 1.0}]}, (MZ, None)),
        ("cdap", {"mass_error_ppm": 0.0}, (MZ, 0.0)),
    ],
)
def test_a_feature_without_a_measured_mz_has_none(tmp_path, creator, fields, expected):
    (row,) = _migrated(_write_view(tmp_path / "old", creator, [fields]))
    assert (row["observed_mz"], row["mass_error_ppm"]) == expected


@pytest.mark.parametrize(
    ("creator", "column", "names", "expected"),
    [
        ("spectronaut", "FG.PrecMz", ["precmz_calibrated"], "FG.PrecMzCalibrated"),
        ("spectronaut", "FG.PrecMz", [], None),
        # Of a merge with a file of QPX 1.4.0, and with one of MaxQuant.
        ("spectronaut", "FG.PrecMz;FG.PrecMzCalibrated", ["precmz_calibrated"], "FG.PrecMzCalibrated"),
        ("spectronaut", "FG.PrecMz;m/z", ["precmz_calibrated"], "FG.PrecMzCalibrated;m/z"),
        ("fragpipe", "M/Z", [], None),
        ("diann", "Precursor.Mz", [], None),
        ("maxquant", "m/z", [], "m/z"),
        # The rows of a merge of several producers keep their m/z.
        ("qpx", "Precursor.Mz", [], "Precursor.Mz"),
    ],
)
def test_the_ontology_names_the_column_of_the_migrated_mz(tmp_path, creator, column, names, expected):
    source = _write_view(tmp_path / "old", creator, [{"additional_intensities": _intensities(*names)}])
    migrate_dataset(_write_ontology(source, column), tmp_path / "new")
    rows = pq.read_table(tmp_path / "new" / "exp.ontology.parquet").to_pylist()
    assert [row["source_column_name"] for row in rows if row["field_name"] == "observed_mz"] == [expected]
