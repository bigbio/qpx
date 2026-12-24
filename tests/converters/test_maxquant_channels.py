"""MaxQuant reporter columns -> SDRF channels, checked against a known channel -> sample truth.

MaxQuant numbers ``Reporter intensity N`` by the channel's position among the
channels it was set up with, in plex (mass) order: the whole plex, or only the
SDRF's channels. Each synthetic input gives the channel at position ``p``
(1-based) the intensity ``p * 1000`` and lists the SDRF labels shuffled, so a
label must come back with the intensity of its own position in its plex.
"""

import csv
import random

import pyarrow.parquet as pq
import pytest

TMT6 = ["TMT126", "TMT127", "TMT128", "TMT129", "TMT130", "TMT131"]
TMT10 = ["TMT126", "TMT127N", "TMT127C", "TMT128N", "TMT128C", "TMT129N", "TMT129C", "TMT130N", "TMT130C", "TMT131"]
TMT11 = TMT10[:9] + ["TMT131N", "TMT131C"]
TMT16 = TMT11 + ["TMT132N", "TMT132C", "TMT133N", "TMT133C", "TMT134N"]
TMT18 = TMT16 + ["TMT134C", "TMT135N"]
ITRAQ4 = ["ITRAQ114", "ITRAQ115", "ITRAQ116", "ITRAQ117"]
ITRAQ8 = ["ITRAQ113", "ITRAQ114", "ITRAQ115", "ITRAQ116", "ITRAQ117", "ITRAQ118", "ITRAQ119", "ITRAQ121"]

# (case id, channels MaxQuant was set up with in position order, SDRF labels used, first MaxQuant column index)
CASES = [
    ("tmt6", TMT6, TMT6, 1),
    ("tmt10", TMT10, TMT10, 0),
    ("tmt16_partial", TMT16, TMT16[:-1], 0),
    ("tmt18", TMT18, TMT18, 1),
    ("itraq4", ITRAQ4, ITRAQ4, 1),
    ("itraq8", ITRAQ8, ITRAQ8, 1),
    # iTRAQ114-117 are channels 2-5 of an 8-plex: the eight reporter columns decide.
    ("itraq8_partial", ITRAQ8, ITRAQ4, 1),
    # Eight TMT11 channels in eight columns, as in PXD014145: no plex has eight channels.
    ("tmt11_set_up_partial", TMT11[3:], TMT11[3:], 0),
    # A TMT10 SDRF on a TMT11 setup: TMT131 has the reporter mass of TMT11's TMT131N, column 10.
    ("tmt10_set_up_as_tmt11", TMT10 + ["TMT131C"], TMT10, 0),
    # A TMT6 SDRF on a TMT10 setup: TMT127 to TMT131 have the reporter masses of TMT10's
    # TMT127N, TMT128C, TMT129N, TMT130C and TMT131, so they read columns 2, 5, 6, 9 and 10.
    (
        "tmt6_set_up_as_tmt10",
        ["TMT126", "TMT127", "TMT127C", "TMT128N", "TMT128", "TMT129", "TMT129C", "TMT130N", "TMT130", "TMT131"],
        TMT6,
        0,
    ),
]

_EVIDENCE_COLUMNS = [
    "Sequence",
    "Modified sequence",
    "Charge",
    "Raw file",
    "Experiment",
    "Type",
    "MS/MS scan number",
    "m/z",
    "Calibrated retention time",
    "Calibrated retention time start",
    "Calibrated retention time finish",
    "PEP",
    "Leading razor protein",
    "Leading proteins",
    "Intensity",
    "Mass",
    "id",
]
_EVIDENCE_VALUES = ["PEPTIDEK", "_PEPTIDEK_", "2", "run1", "EXP1", "MULTI-MSMS", "100", "450.25"]
_EVIDENCE_VALUES += ["30.0", "29.5", "30.5", "0.01", "P1", "P1", "1000", "898.5", "1"]


def _reporter(n, offset, suffix=""):
    """``(column, value)`` pairs: the channel at position p reads p * 1000, the corrected one p * 1000 + 1."""
    raw = [(f"Reporter intensity {p + offset}{suffix}", str((p + 1) * 1000)) for p in range(n)]
    corrected = [(f"Reporter intensity corrected {p + offset}{suffix}", str((p + 1) * 1000 + 1)) for p in range(n)]
    return raw + corrected


def _write_tsv(path, pairs):
    path.write_text("\t".join(c for c, _ in pairs) + "\n" + "\t".join(v for _, v in pairs) + "\n")
    return path


def _write_inputs(tmp_path, plex, labels, offset, shuffle=True):
    evidence = _write_tsv(
        tmp_path / "evidence.txt", list(zip(_EVIDENCE_COLUMNS, _EVIDENCE_VALUES)) + _reporter(len(plex), offset)
    )
    pg_head = [("Protein IDs", "P1"), ("Majority protein IDs", "P1"), ("MS/MS count EXP1", "3")]
    protein_groups = _write_tsv(tmp_path / "proteinGroups.txt", pg_head + _reporter(len(plex), offset, " EXP1"))
    ordered = random.Random(7).sample(labels, len(labels)) if shuffle else labels
    sdrf = tmp_path / "sdrf.tsv"
    sdrf.write_text(
        "source name\tcomment[data file]\tcomment[label]\n" + "".join(f"S_{label}\trun1.raw\t{label}\n" for label in ordered)
    )
    return evidence, protein_groups, sdrf


@pytest.mark.parametrize(("plex", "labels", "offset"), [case[1:] for case in CASES], ids=[case[0] for case in CASES])
def test_reporter_columns_map_to_sdrf_channels(tmp_path, plex, labels, offset):
    """Every SDRF label reads its own plex position, in feature and pg, whatever the SDRF order."""
    from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter
    from qpx.converters.maxquant.pg_adapter import MaxQuantPgAdapter

    evidence, protein_groups, sdrf = _write_inputs(tmp_path, plex, labels, offset)
    expected = {label: (plex.index(label) + 1) * 1000.0 for label in labels}

    with MaxQuantFeatureAdapter() as adapter:
        adapter.convert(str(evidence), str(tmp_path / "feature.parquet"), sdrf_path=str(sdrf))
    (feature,) = pq.read_table(tmp_path / "feature.parquet").to_pylist()
    assert {e["label"]: e["intensity"] for e in feature["intensities"]} == expected
    corrected = {e["label"]: e["intensities"][0]["intensity_value"] for e in feature["additional_intensities"]}
    assert corrected == {label: value + 1 for label, value in expected.items()}

    with MaxQuantPgAdapter() as adapter:
        adapter.convert(str(protein_groups), str(tmp_path / "pg.parquet"), sdrf_path=str(sdrf), evidence_path=str(evidence))
    pg = pq.read_table(tmp_path / "pg.parquet").to_pylist()
    assert {row["label"]: row["intensity"] for row in pg} == expected


@pytest.mark.parametrize(("plex", "labels", "offset"), [case[1:] for case in CASES], ids=[case[0] for case in CASES])
def test_reporter_sites_map_to_sdrf_channels(tmp_path, plex, labels, offset):
    """Sites.txt holds only the corrected reporter columns, which size the plex as the primary ones do."""
    from qpx.converters.maxquant.pg_adapter import MaxQuantPgAdapter
    from qpx.writers import SiteWriter

    evidence, _, sdrf = _write_inputs(tmp_path, plex, labels, offset)
    corrected = [pair for pair in _reporter(len(plex), offset, " EXP1") if "corrected" in pair[0]]
    sites = _write_tsv(tmp_path / "Phospho (STY)Sites.txt", [("Protein", "P1"), ("Position", "12"), *corrected])
    with MaxQuantPgAdapter() as adapter, SiteWriter(tmp_path / "x.site.parquet") as writer:
        adapter.write_sites([sites], evidence, sdrf, writer)
    rows = pq.read_table(tmp_path / "x.site.parquet").to_pylist()
    assert {row["label"]: row["intensity"] for row in rows} == {label: (plex.index(label) + 1) * 1000.0 + 1 for label in labels}


_ITRAQ4_REAGENT = ["iTRAQ reagent 114", "iTRAQ reagent 115", "iTRAQ reagent 116", "iTRAQ reagent 117"]


@pytest.mark.parametrize(
    ("plex", "labels", "written", "offset"),
    [
        (ITRAQ4, _ITRAQ4_REAGENT, ITRAQ4, 1),
        (TMT10, [f"AC=MS:1002616;NT={label}" for label in TMT10], TMT10, 0),
    ],
    ids=["itraq_reagent", "tmt_ontology"],
)
def test_reporter_labels_are_written_canonically(tmp_path, plex, labels, written, offset):
    """Other spellings of a channel map by the channel they name and are written in its canonical form."""
    from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter

    evidence, _, sdrf = _write_inputs(tmp_path, plex, labels, offset)
    with MaxQuantFeatureAdapter() as adapter:
        adapter.convert(str(evidence), str(tmp_path / "feature.parquet"), sdrf_path=str(sdrf))
    (feature,) = pq.read_table(tmp_path / "feature.parquet").to_pylist()
    assert {e["label"]: e["intensity"] for e in feature["intensities"]} == {
        label: (index + 1) * 1000.0 for index, label in enumerate(written)
    }


@pytest.mark.parametrize(
    "spell",
    [lambda label: label, lambda label: f"AC=MS:1002616;NT={label}", str.lower],
    ids=["plain", "ontology", "lower_case"],
)
def test_pg_keeps_identified_channels_without_intensity(tmp_path, spell):
    """A channel the SDRF assigns keeps its pg row without an intensity when its plex has MS/MS evidence.

    This holds for every SDRF spelling of the label, including the ontology
    form ``AC=MS:1002616;NT=TMT127C``: the label is matched to the SDRF
    samples in the spelling the channels are keyed by. The SDRF lists the
    labels in plex order; the tests above cover shuffled ones.
    """
    from qpx.converters.maxquant.pg_adapter import MaxQuantPgAdapter

    labels = [spell(label) for label in TMT10]
    evidence, protein_groups, sdrf = _write_inputs(tmp_path, TMT10, labels, 0, shuffle=False)
    pairs = [("Protein IDs", "P1"), ("Majority protein IDs", "P1"), ("MS/MS count EXP1", "3")]
    pairs += [(f"Reporter intensity {p} EXP1", "0" if label == "TMT127C" else "1000") for p, label in enumerate(TMT10)]
    _write_tsv(protein_groups, pairs)
    with MaxQuantPgAdapter() as adapter:
        adapter.convert(str(protein_groups), str(tmp_path / "pg.parquet"), sdrf_path=str(sdrf), evidence_path=str(evidence))
    rows = pq.read_table(tmp_path / "pg.parquet").to_pylist()
    assert len(rows) == len(TMT10)
    assert [row["label"].upper().endswith("TMT127C") for row in rows if row["intensity"] is None] == [True]


_MSMS = (
    "Sequence\tModified sequence\tCharge\tRaw file\tScan number\tm/z\tMass\tPEP\tReverse\tScore\tProteins\n"
    "PEPTIDER\t_PEPTIDER_\t2\trun1\t100\t478.73\t955.46\t0.01\t\t100\tP1\n"
)


@pytest.mark.parametrize("views", ["feature", "psm", "psm_with_evidence"])
def test_unmappable_labels_fail_before_writing(tmp_path, views):
    """Labels of no single plex stop every conversion, the PSM view's included, before any view is written."""
    from qpx.converters.maxquant.converter import MaxQuantConverter
    from qpx.core.constants import PSM

    # TMT127 (6-plex) and TMT127N (10-plex) belong to no single plex.
    evidence, _, sdrf = _write_inputs(tmp_path, TMT10, ["TMT126", "TMT127", "TMT127N"], 0)
    msms = tmp_path / "msms.txt"
    msms.write_text(_MSMS)
    inputs = {
        "feature": {"evidence_file": str(evidence)},
        "psm": {"msms_file": str(msms), "structures": [PSM]},
        "psm_with_evidence": {"msms_file": str(msms), "evidence_file": str(evidence), "structures": [PSM]},
    }[views]
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="match no TMT plex"):
        MaxQuantConverter().convert(output_folder=str(out), sdrf_file=str(sdrf), **inputs)
    assert list(out.glob("*.parquet")) == []


def test_reporter_columns_without_sdrf_warn(tmp_path, caplog):
    """Without an SDRF the reporter columns cannot be mapped; say so instead of dropping them silently."""
    from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter

    evidence, _, _ = _write_inputs(tmp_path, TMT10, TMT10, 0)
    with MaxQuantFeatureAdapter() as adapter, caplog.at_level("WARNING"):
        adapter.convert(str(evidence), str(tmp_path / "feature.parquet"))
    assert "reporter intensity columns but no SDRF declares the channels" in caplog.text


@pytest.mark.parametrize(
    ("labels", "n_columns"),
    [(TMT11, 8), (TMT11, 10), (TMT10[:6], 8)],
    ids=["tmt11_in_8_columns", "tmt11_in_10_columns", "six_tmt10_channels_in_8_columns"],
)
def test_labels_no_column_count_places_fail(labels, n_columns):
    """Labels neither one per reporter column nor of a plex of that many channels fail: which column holds which is unknown."""
    from qpx.converters.channel_labels import plex_for_columns

    with pytest.raises(ValueError, match=f"has {n_columns} reporter columns"):
        plex_for_columns("TMT", set(labels), n_columns)


@pytest.mark.parametrize("table", ["evidence.txt", "msms.txt"])
@pytest.mark.parametrize(("fields", "error"), [({}, pytest.approx(-2.6, abs=0.1)), ({"Charge": "0", "Mass": ""}, None)])
def test_measured_mz_carries_the_isobaric_label(tmp_path, table, fields, error):
    """MaxQuant's m/z leaves the TMT label out and its mass error includes it, in msms.txt as in evidence.txt.

    The measured m/z does not need the calculated one, which a row without a charge or mass lacks.
    """
    from qpx.converters.maxquant.feature_adapter import MaxQuantFeatureAdapter
    from qpx.converters.maxquant.psm_adapter import MaxQuantPsmAdapter

    _, _, sdrf = _write_inputs(tmp_path, TMT10, TMT10, 0)
    # A precursor of PXD014145 (MaxQuant 1.6.0.16), which both tables list with these values.
    row = dict(zip(_EVIDENCE_COLUMNS, _EVIDENCE_VALUES)) | {"Sequence": "AAAAAAAK", "Modified sequence": "_AAAAAAAK_"}
    row |= {"m/z": "322.689939", "Mass": "643.365324", "Mass error [ppm]": "710160", "Scan number": "100", "Proteins": "P1"}
    row |= fields
    source = _write_tsv(tmp_path / table, list(row.items()) + _reporter(len(TMT10), 0))
    with (MaxQuantFeatureAdapter if table == "evidence.txt" else MaxQuantPsmAdapter)() as adapter:
        adapter.convert(str(source), str(tmp_path / "out.parquet"), sdrf_path=str(sdrf))
    (converted,) = pq.read_table(tmp_path / "out.parquet").to_pylist()
    assert converted["peptidoform"] == "[UNIMOD:737]-AAAAAAAK[UNIMOD:737]"
    assert converted["observed_mz"] == pytest.approx(551.85144, abs=1e-3)
    assert converted["mass_error_ppm"] == error


def _quote_all(path):
    """Write the table *path* again with every field quoted, as a table saved with ``csv.QUOTE_ALL`` is."""
    rows = list(csv.reader(path.read_text().splitlines(), delimiter="\t"))
    with path.open("w", newline="") as handle:
        csv.writer(handle, delimiter="\t", quoting=csv.QUOTE_ALL).writerows(rows)
    return path


@pytest.mark.parametrize("quoted", [False, True], ids=["plain", "quoted"])
@pytest.mark.parametrize("eight_columns", ["feature", "pg", "pg_beside_feature", "sites_beside_feature"])
def test_unplaceable_labels_fail_before_writing(tmp_path, eight_columns, quoted):
    """Eleven TMT11 labels and a table of eight reporter columns stop the conversion before any view is written.

    Every table to be read is checked first: protein groups or sites converted after valid features fail first too.
    """
    from qpx.converters.maxquant.converter import MaxQuantConverter
    from qpx.core.constants import FEATURE, PG

    evidence, protein_groups, sdrf = _write_inputs(tmp_path, TMT11, TMT11, 0)
    evidence_8 = _write_tsv(tmp_path / "evidence_8.txt", list(zip(_EVIDENCE_COLUMNS, _EVIDENCE_VALUES)) + _reporter(8, 0))
    pg_head = [("Protein IDs", "P1"), ("Majority protein IDs", "P1"), ("MS/MS count EXP1", "3")]
    protein_groups_8 = _write_tsv(tmp_path / "proteinGroups_8.txt", pg_head + _reporter(8, 0, " EXP1"))
    corrected = [pair for pair in _reporter(8, 0, " EXP1") if "corrected" in pair[0]]
    sites_8 = _write_tsv(tmp_path / "Phospho (STY)Sites.txt", [("Protein", "P1"), ("Position", "12"), *corrected])
    if quoted:
        for table in (evidence_8, protein_groups_8, sites_8):
            _quote_all(table)
    inputs = {
        "feature": {"evidence_file": str(evidence_8)},
        "pg": {"protein_groups_file": str(protein_groups_8), "structures": [PG]},
        "pg_beside_feature": {
            "evidence_file": str(evidence),
            "protein_groups_file": str(protein_groups_8),
            "structures": [FEATURE, PG],
        },
        "sites_beside_feature": {
            "evidence_file": str(evidence),
            "protein_groups_file": str(protein_groups),
            "sites_files": [str(sites_8)],
        },
    }[eight_columns]
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="has 8 reporter columns"):
        MaxQuantConverter().convert(output_folder=str(out), sdrf_file=str(sdrf), **inputs)
    assert list(out.glob("*.parquet")) == []
