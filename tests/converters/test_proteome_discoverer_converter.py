"""Proteome Discoverer text exports: both header spellings, reporter channels, file groups and identification-only input."""

import re

import pandas as pd
import pyarrow.parquet as pq
import pytest

from qpx.converters.proteome_discoverer import ProteomeDiscovererConverter
from qpx.converters.proteome_discoverer.converter import _check_sdrf
from qpx.converters.proteome_discoverer.pg_adapter import _abundance_columns
from qpx.converters.proteome_discoverer.reports import peptide_identity
from tests.conftest import read_view_table

_RUN = "plex1_F1"


def _psm_row(**overrides):
    row = {
        "Confidence": "High",
        "Identifying Node": "Sequest HT (A4)",
        "PSM Ambiguity": "Unambiguous",
        "Annotated Sequence": "[K].mPEPTIDEk.[A]",
        "Modifications": "N-Term(TMTpro); K9(TMTpro)",
        "Master Protein Accessions": "P12345",
        "Protein Accessions": "P12345",
        "Number of Missed Cleavages": "0",
        "Charge": "2",
        "Rank": "1",
        "mz in Da": "800.5",
        "Delta M in ppm": "1.5",
        "Isolation Interference in Percent": "10",
        "Intensity": "5000",
        "RT in min": "10",
        "First Scan": "100",
        "File ID": "F1.1",
        "Abundance 126": "10",
        "Abundance 127N": "",
        "Quan Info": "",
        "XCorr": "3.5",
        "q-Value": "0.001",
        "PEP": "0.01",
    }
    return {**row, **overrides}


def _proteins(tmp_path):
    rows = [
        {
            "Master": "IsMasterProtein",
            "Protein Group IDs": "1",
            "Accession": "P12345",
            "Description": "A protein",
            "Exp Protein Group q-value Combined": "0.0",
            "Contaminant": "False",
            "Number of Peptides": "3",
            "Number of Unique Peptides": "2",
            "Number of AAs": "100",
            "Coverage in Percent": "4",
            "MW in kDa": "20.5",
            "Gene Symbol": "GENE1",
            "Abundance F1 126 Sample CORT": "100",
            "Abundance F1 127N Sample CORT": "",
            "Abundances Normalized F1 126 Sample CORT": "90",
        },
        {"Master": "None", "Protein Group IDs": "1", "Accession": "P99999"},
    ]
    path = tmp_path / "Proteins.txt"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def _input_files(tmp_path):
    path = tmp_path / "InputFiles.txt"
    name = rf"E:\PD\{_RUN}.raw"
    pd.DataFrame([{"Study File ID": "F1.1", "File Name": name}]).to_csv(path, sep="\t", index=False)
    return path


def _convert(tmp_path, psm_rows, *, proteins=True, **options):
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame(psm_rows).to_csv(psms, sep="\t", index=False)
    out = tmp_path / "out"
    ProteomeDiscovererConverter(out).convert(
        psms,
        _proteins(tmp_path) if proteins else None,
        input_files=_input_files(tmp_path),
        output_prefix="pd",
        **options,
    )
    return out


@pytest.mark.parametrize(
    ("modifications", "peptidoform"),
    [
        ("N-Term(TMTpro); K9(TMTpro)", "[UNIMOD:2016]-MPEPTIDEK[UNIMOD:2016]"),
        ("M1(Oxidation)", "M[UNIMOD:35]PEPTIDEK"),
        ("N-Term(Prot)(Acetyl)", "[UNIMOD:1]-MPEPTIDEK"),
        ("", "MPEPTIDEK"),
    ],
)
def test_modifications_become_a_peptidoform(modifications, peptidoform):
    assert peptide_identity("MPEPTIDEK", modifications)[0] == peptidoform


def test_unreadable_modification_is_an_error():
    with pytest.raises(ValueError, match="Unreadable"):
        peptide_identity("PEPTIDEK", "somewhere")


def test_psm_takes_run_from_input_files_and_scores_from_either_spelling(tmp_path):
    psm = read_view_table(_convert(tmp_path, [_psm_row()]) / "pd.psm.parquet").to_pylist()[0]

    assert (psm["run_file_name"], psm["scan"], psm["charge"]) == (_RUN, [100], 2)
    assert psm["sequence"] == "MPEPTIDEK"
    assert psm["rt"] == pytest.approx(600.0)
    assert (psm["qvalue"], psm["posterior_error_probability"]) == (pytest.approx(0.001), pytest.approx(0.01))
    assert psm["pass_threshold"] is True
    scores = {score["score_name"]: score["score_value"] for score in psm["additional_scores"]}
    assert scores["rank"] == 1
    assert scores["parent_ion_fraction"] == pytest.approx(0.9)


def test_feature_holds_the_parent_ion_fraction_only_as_its_column(tmp_path):
    """The PSM keeps it as a score; the feature view has a column of that name (#377)."""
    feature = read_view_table(_convert(tmp_path, [_psm_row()]) / "pd.feature.parquet").to_pylist()[0]

    assert feature["parent_ion_fraction"] == pytest.approx(0.9)
    assert "parent_ion_fraction" not in {score["score_name"] for score in feature["additional_scores"]}


@pytest.mark.parametrize(
    ("left", "right", "score_name"),
    [
        ("Delta Score", "DeltaScore", "delta_score"),
        ("SVM Score", "Percolator SVMScore", "percolator_svm_score"),
    ],
)
def test_equal_score_aliases_are_stored_once_in_psm_and_feature(tmp_path, left, right, score_name):
    """The two spellings of the same numeric score produce one entry in each view."""
    out = _convert(tmp_path, [_psm_row(**{left: "0.25", right: "0.250"})])

    for view in ("psm", "feature"):
        scores = read_view_table(out / f"pd.{view}.parquet")["additional_scores"][0].as_py()
        assert [score for score in scores if score["score_name"] == score_name] == [
            {"score_name": score_name, "score_value": 0.25, "higher_better": True}
        ]


@pytest.mark.parametrize(("left", "right"), [("Delta Score", "DeltaScore"), ("SVM Score", "Percolator SVMScore")])
def test_conflicting_score_aliases_stop_the_conversion(tmp_path, left, right):
    """The error names both cells, even when rank filtering would drop their row."""
    row = _psm_row(**{left: "0.25", right: "0.5", "Rank": "2"})
    with pytest.raises(ValueError, match=rf"'{left}'='0.25', '{right}'='0.5'"):
        _convert(tmp_path, [_psm_row(), row], rank1_only=True)
    assert not list((tmp_path / "out").glob("*.parquet"))


def test_ptmrs_probabilities_localize_the_modification(tmp_path):
    row = _psm_row(
        **{
            "Annotated Sequence": "SAtK",
            "Modifications": "T3(Phospho)",
            "ptmRS Phospho Site Probabilities": "S(1): 1.5; T(3): 98.5",
        }
    )
    psm = pq.read_table(_convert(tmp_path, [row]) / "pd.psm.parquet").to_pylist()[0]

    assert psm["peptidoform"] == "SAT[UNIMOD:21]K"
    candidates = {(c["position"], c["assigned"]): c["probability"] for c in psm["modification_candidates"]}
    assert candidates == {(1, False): pytest.approx(0.015), (3, True): pytest.approx(0.985)}


def test_two_engines_on_one_spectrum_keep_one_psm_and_rank1_only_drops_the_others(tmp_path):
    rows = [
        _psm_row(**{"Identifying Node": "Comet", "q-Value": "0.01"}),
        _psm_row(),
        _psm_row(**{"Annotated Sequence": "OTHERK", "Modifications": "", "Rank": "2"}),
    ]
    out = _convert(tmp_path, rows)
    psms = pq.read_table(out / "pd.psm.parquet").to_pylist()
    assert sorted(psm["sequence"] for psm in psms) == ["MPEPTIDEK", "OTHERK"]
    assert next(psm for psm in psms if psm["sequence"] == "MPEPTIDEK")["qvalue"] == pytest.approx(0.001)

    out = _convert(tmp_path, rows, rank1_only=True)
    assert pq.read_table(out / "pd.psm.parquet").num_rows == 1


def test_tied_hits_on_one_spectrum_keep_the_smallest_mass_error(tmp_path):
    """Equal rank and q-value: the absolute mass error, then PEP and export row decide, as for the feature."""
    rows = [
        _psm_row(**{"mz in Da": "800.958", "Delta M in ppm": "572"}),
        _psm_row(**{"Identifying Node": "Comet", "Delta M in ppm": "0.01"}),
    ]
    psms = pq.read_table(_convert(tmp_path, rows) / "pd.psm.parquet").to_pylist()

    assert len(psms) == 1
    assert psms[0]["observed_mz"] == pytest.approx(800.5)


def test_reporter_values_are_added_in_value_order(tmp_path):
    """A window gives the rows of a partition in no fixed order: added in value order, a sum keeps its last bit.

    In scan order these values add up to 6817336.5 in float32, in value order to 6817336.0.
    """
    rows = [
        _psm_row(**{"First Scan": str(100 + index), "Abundance 126": value})
        for index, value in enumerate(["6805130.65", "8489.2", "3716.4"])
    ]
    feature = pq.read_table(_convert(tmp_path, rows) / "pd.feature.parquet").to_pylist()[0]
    assert feature["intensities"][0] == {"label": "TMT126", "intensity": 6817336.0}


def test_psms_and_features_follow_the_export_order(tmp_path):
    """A window returns rows in no fixed order: PSMs are written in export order, features at the row of their PSM."""
    sequences = ["ALPHAK", "BETAK", "GAMMAK", "DELTAK", "EPSILONK", "ZETAK", "ETAK", "THETAK"]
    # Scans fall along the export, so a feature keeps the last PSM of its peptide.
    rows = [
        _psm_row(**{"First Scan": str(500 - row), "Annotated Sequence": sequence, "Modifications": ""})
        for row, sequence in enumerate(sequences * 4)
    ]
    out = _convert(tmp_path, rows)

    assert [psm["scan"] for psm in pq.read_table(out / "pd.psm.parquet").to_pylist()] == [[500 - row] for row in range(32)]
    assert [feature["sequence"] for feature in pq.read_table(out / "pd.feature.parquet").to_pylist()] == sequences


def test_pepmap_lists_the_proteins_of_every_converted_precursor(tmp_path):
    rows = [
        _psm_row(**{"Protein Accessions": "P99999"}),
        _psm_row(**{"First Scan": "101", "Charge": "3", "Protein Accessions": "P12345"}),
    ]
    pepmap = pq.read_table(_convert(tmp_path, rows) / "pd.pepmap.parquet").to_pylist()

    assert len(pepmap) == 1
    assert [protein["accession"] for protein in pepmap[0]["pg_accessions"]] == ["P12345", "P99999"]
    assert pepmap[0]["is_unique"] is False


def test_feature_group_unique_against_the_proteins_groups(tmp_path):
    """A precursor is specific to its group unless one of its proteins leads or joins another group."""
    rows = [
        _psm_row(**{"Protein Accessions": "P12345;P99999"}),
        _psm_row(**{"Annotated Sequence": "[K].mOTHERk.[A]", "First Scan": "101", "Protein Accessions": "P12345;P77777"}),
        _psm_row(**{"Annotated Sequence": "[K].mSHAREDk.[A]", "First Scan": "102", "Protein Accessions": "P12345;P55555"}),
    ]
    proteins = pd.read_csv(_proteins(tmp_path), sep="\t", dtype=str)
    other = pd.DataFrame([{"Master": "IsMasterProtein", "Protein Group IDs": "2", "Accession": "P55555"}])
    pd.concat([proteins, other]).to_csv(tmp_path / "Proteins.txt", sep="\t", index=False)
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame(rows).to_csv(psms, sep="\t", index=False)
    out = tmp_path / "out"
    ProteomeDiscovererConverter(out).convert(
        psms, tmp_path / "Proteins.txt", input_files=_input_files(tmp_path), output_prefix="pd"
    )

    features = pq.read_table(out / "pd.feature.parquet").to_pylist()
    # P99999 is in P12345's group and P77777 in no group; P55555 leads another group.
    assert {row["sequence"]: row["is_group_unique"] for row in features} == {
        "MPEPTIDEK": True,
        "MOTHERK": True,
        "MSHAREDK": False,
    }


def test_a_protein_in_two_groups_makes_its_precursors_shared(tmp_path):
    """P99999 is in P12345's group and in P55555's: a precursor mapping to it is neither group unique nor unique."""
    rows = [
        _psm_row(**{"Protein Accessions": "P12345;P99999"}),
        _psm_row(**{"Annotated Sequence": "[K].mONLYk.[A]", "First Scan": "101", "Protein Accessions": "P99999"}),
    ]
    proteins = pd.read_csv(_proteins(tmp_path), sep="\t", dtype=str)
    proteins.loc[proteins["Accession"] == "P99999", "Protein Group IDs"] = "1;2"
    other = pd.DataFrame([{"Master": "IsMasterProtein", "Protein Group IDs": "2", "Accession": "P55555"}])
    pd.concat([proteins, other]).to_csv(tmp_path / "Proteins.txt", sep="\t", index=False)
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame(rows).to_csv(psms, sep="\t", index=False)
    out = tmp_path / "out"
    ProteomeDiscovererConverter(out).convert(
        psms, tmp_path / "Proteins.txt", input_files=_input_files(tmp_path), output_prefix="pd"
    )

    features = pq.read_table(out / "pd.feature.parquet", columns=["sequence", "unique", "is_group_unique"]).to_pylist()
    assert {row["sequence"]: (row["unique"], row["is_group_unique"]) for row in features} == {
        "MPEPTIDEK": (False, False),
        "MONLYK": (False, False),
    }


def test_without_protein_accessions_a_group_of_several_proteins_is_not_unique(tmp_path):
    """The proteins the precursor maps to are unknown, but P12345's group also holds P99999."""
    out = _convert(tmp_path, [_psm_row(**{"Protein Accessions": ""})])
    (row,) = pq.read_table(out / "pd.feature.parquet", columns=["pg_accessions", "unique", "is_group_unique"]).to_pylist()
    assert ([p["accession"] for p in row["pg_accessions"]], row["unique"], row["is_group_unique"]) == (
        ["P12345", "P99999"],
        False,
        None,
    )


def test_without_protein_accessions_masters_of_two_groups_make_a_precursor_shared(tmp_path):
    """The master proteins of the precursor's groups are proteins it maps to: one of another group makes it shared."""
    proteins = pd.read_csv(_proteins(tmp_path), sep="\t", dtype=str)
    proteins = proteins[proteins["Accession"] == "P12345"]
    other = pd.DataFrame([{"Master": "IsMasterProtein", "Protein Group IDs": "2", "Accession": "P55555"}])
    pd.concat([proteins, other]).to_csv(tmp_path / "Proteins.txt", sep="\t", index=False)
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame([_psm_row(**{"Master Protein Accessions": "P12345; P55555", "Protein Accessions": ""})]).to_csv(
        psms, sep="\t", index=False
    )
    out = tmp_path / "out"
    ProteomeDiscovererConverter(out).convert(
        psms, tmp_path / "Proteins.txt", input_files=_input_files(tmp_path), output_prefix="pd"
    )
    (row,) = pq.read_table(out / "pd.feature.parquet", columns=["pg_accessions", "unique", "is_group_unique"]).to_pylist()
    assert ([p["accession"] for p in row["pg_accessions"]], row["unique"], row["is_group_unique"]) == (["P12345"], False, False)


def test_the_proteins_of_every_psm_of_a_precursor_decide_its_specificity(tmp_path):
    """A precursor summed over two spectra maps to the proteins of both PSMs, not those of the representative alone."""
    proteins = pd.read_csv(_proteins(tmp_path), sep="\t", dtype=str)
    proteins[proteins["Accession"] == "P12345"].to_csv(tmp_path / "Proteins.txt", sep="\t", index=False)
    psms = tmp_path / "PSMs.txt"
    rows = [
        _psm_row(),  # the representative, by its q-value
        _psm_row(**{"First Scan": "101", "q-Value": "0.01", "Protein Accessions": "Cont_P55555; P12345"}),
    ]
    pd.DataFrame(rows).to_csv(psms, sep="\t", index=False)
    out = tmp_path / "out"
    ProteomeDiscovererConverter(out).convert(
        psms, tmp_path / "Proteins.txt", input_files=_input_files(tmp_path), output_prefix="pd"
    )
    (row,) = pq.read_table(out / "pd.feature.parquet", columns=["pg_accessions", "unique", "is_group_unique"]).to_pylist()
    assert ([p["accession"] for p in row["pg_accessions"]], row["unique"], row["is_group_unique"]) == (["P12345"], False, True)
    (mapping,) = pq.read_table(out / "pd.pepmap.parquet").to_pylist()
    assert sorted(p["accession"] for p in mapping["pg_accessions"]) == ["Cont_P55555", "P12345"]


@pytest.mark.parametrize(
    ("representative", "second", "mapped"),
    [
        (("P12345; P55555", ""), ("P12345", "P12345"), ["P12345", "P55555"]),
        (("P12345", "P12345"), ("P55555", ""), ["P12345", "P55555"]),
        (("P12345", ""), ("P55555", ""), None),
    ],
    ids=["masters of the representative", "masters of another psm", "no psm lists its proteins"],
)
def test_the_master_proteins_of_every_psm_of_a_precursor_decide_its_specificity(tmp_path, representative, second, mapped):
    """A master protein of another group makes the precursor shared, whichever of its PSMs names it."""
    proteins = pd.read_csv(_proteins(tmp_path), sep="\t", dtype=str)
    proteins = proteins[proteins["Accession"] == "P12345"]
    other = pd.DataFrame([{"Master": "IsMasterProtein", "Protein Group IDs": "2", "Accession": "P55555"}])
    pd.concat([proteins, other]).to_csv(tmp_path / "Proteins.txt", sep="\t", index=False)
    psms = tmp_path / "PSMs.txt"
    columns = ("Master Protein Accessions", "Protein Accessions")
    rows = [
        _psm_row(**dict(zip(columns, representative))),
        _psm_row(**{"First Scan": "101", "q-Value": "0.01", **dict(zip(columns, second))}),
    ]
    pd.DataFrame(rows).to_csv(psms, sep="\t", index=False)
    out = tmp_path / "out"
    ProteomeDiscovererConverter(out).convert(
        psms, tmp_path / "Proteins.txt", input_files=_input_files(tmp_path), output_prefix="pd"
    )
    columns = ["pg_accessions", "unique", "is_group_unique", "intensities"]
    (row,) = pq.read_table(out / "pd.feature.parquet", columns=columns).to_pylist()
    assert row["intensities"][0]["intensity"] == 20.0  # both spectra of 10 are the precursor's
    assert ([p["accession"] for p in row["pg_accessions"]], row["unique"], row["is_group_unique"]) == (["P12345"], False, False)
    pepmap = out / "pd.pepmap.parquet"
    if mapped is None:  # master proteins alone are not every protein the peptide maps to
        assert not pepmap.exists()
    else:
        (mapping,) = pq.read_table(pepmap).to_pylist()
        assert sorted(p["accession"] for p in mapping["pg_accessions"]) == mapped


def test_a_precursor_without_a_master_protein_has_no_specificity(tmp_path):
    """Without a master protein its group is unresolved, so neither flag is known."""
    out = _convert(tmp_path, [_psm_row(**{"Master Protein Accessions": ""})])
    (row,) = pq.read_table(out / "pd.feature.parquet", columns=["pg_accessions", "unique", "is_group_unique"]).to_pylist()
    assert (row["pg_accessions"], row["unique"], row["is_group_unique"]) == (None, None, None)


def test_feature_sums_the_reporters_of_the_used_psms(tmp_path):
    rows = [
        _psm_row(),
        _psm_row(**{"First Scan": "101", "Abundance 126": "5", "Abundance 127N": "7", "q-Value": "0.1"}),
        _psm_row(**{"First Scan": "102", "Abundance 126": "1000", "Quan Info": "ExcludedByMethod"}),
        _psm_row(**{"First Scan": "103", "Abundance 126": "1000", "PSM Ambiguity": "Rejected"}),
        # A second engine's hit on the first spectrum counts that spectrum once.
        _psm_row(**{"Identifying Node": "Comet", "q-Value": "0.01"}),
    ]
    features = pq.read_table(_convert(tmp_path, rows) / "pd.feature.parquet").to_pylist()

    assert len(features) == 1
    feature = features[0]
    assert feature["intensities"] == [{"label": "TMT126", "intensity": 15.0}, {"label": "TMT127N", "intensity": 7.0}]
    assert feature["additional_intensities"][0]["intensities"][0]["intensity_name"] == "ms1_intensity"
    assert feature["scan"] == [100]
    # It maps to P12345 alone, which leads a group of two: specific to the group, not unique.
    assert (feature["unique"], feature["is_group_unique"]) == (False, True)
    assert feature["anchor_protein"] == "P12345"
    assert [protein["accession"] for protein in feature["pg_accessions"]] == ["P12345", "P99999"]
    assert feature["gg_names"] == ["GENE1"]


def test_feature_counts_each_spectrum_once_for_its_first_candidate(tmp_path):
    """Rank, then q-value, absolute mass error, PEP and export row pick the candidate a spectrum counts for."""
    phospho_s4 = "N-Term(TMTpro); S4(Phospho); K9(TMTpro)"
    rows = [
        _psm_row(**{"First Scan": "200", "q-Value": "0.01"}),
        _psm_row(**{"First Scan": "200", "Annotated Sequence": "OTHERK", "Modifications": "", "Rank": "2"}),
        _psm_row(**{"First Scan": "201", "Annotated Sequence": "OTHERK", "Modifications": "", "Rank": "2", "Abundance 126": "4"}),
        _psm_row(**{"First Scan": "202", "Annotated Sequence": "THIRDK", "Modifications": "", "Delta M in ppm": "-2.0"}),
        _psm_row(**{"First Scan": "202", "Annotated Sequence": "ANOTHERK", "Modifications": "", "Delta M in ppm": "1.0"}),
        # Site candidates with equal scores: the first row of the export wins.
        _psm_row(**{"First Scan": "203", "Annotated Sequence": "SPESTIDEK", "Modifications": phospho_s4, "Abundance 126": "3"}),
        _psm_row(
            **{
                "First Scan": "203",
                "Annotated Sequence": "SPESTIDEK",
                "Modifications": "N-Term(TMTpro); S1(Phospho); K9(TMTpro)",
                "Abundance 126": "3",
            }
        ),
    ]
    features = pq.read_table(_convert(tmp_path, rows) / "pd.feature.parquet").to_pylist()

    assert {(f["peptidoform"], f["intensities"][0]["intensity"]) for f in features} == {
        (peptide_identity("MPEPTIDEK", "N-Term(TMTpro); K9(TMTpro)")[0], 10.0),
        (peptide_identity("OTHERK", "")[0], 4.0),
        (peptide_identity("ANOTHERK", "")[0], 10.0),
        (peptide_identity("SPESTIDEK", phospho_s4)[0], 3.0),
    }


def test_label_free_feature_takes_the_largest_ms1_abundance(tmp_path):
    rows = [
        {k: v for k, v in _psm_row(**{"Intensity": intensity, "First Scan": scan}).items() if not k.startswith("Abundance")}
        for intensity, scan in (("100", "1"), ("300", "2"))
    ]
    # Two engines on one spectrum: spectral_count counts the spectrum once.
    rows.append({**rows[1], "Identifying Node": "Comet"})
    feature = pq.read_table(_convert(tmp_path, rows) / "pd.feature.parquet").to_pylist()[0]

    assert feature["intensities"] == [{"label": "LFQ", "intensity": 300.0}]
    assert feature["rt"] == pytest.approx(600.0)
    assert feature["additional_intensities"][0]["intensities"] == [{"intensity_name": "spectral_count", "intensity_value": 2.0}]


def test_label_free_precursors_of_one_spectrum_count_apart(tmp_path):
    """PD gives each precursor of a chimeric spectrum its own MS1 abundance."""
    rows = [
        {k: v for k, v in _psm_row(**overrides).items() if not k.startswith("Abundance")}
        for overrides in (
            {"Intensity": "100"},
            {"Annotated Sequence": "OTHERK", "Modifications": "", "mz in Da": "650.3", "Intensity": "300"},
        )
    ]
    features = pq.read_table(_convert(tmp_path, rows) / "pd.feature.parquet").to_pylist()

    assert sorted(f["intensities"][0]["intensity"] for f in features) == [100.0, 300.0]


def test_ms1_label_abundances_stop_the_conversion(tmp_path):
    row = {k: v for k, v in _psm_row().items() if not k.startswith("Abundance")}
    with pytest.raises(ValueError, match="MS1-label"):
        _convert(tmp_path, [{**row, "Abundance Light": "10"}])


def _sdrf(tmp_path, labels, run=_RUN):
    """An SDRF of one sample per label of *run*, or per (label, run) pair."""
    path = tmp_path / "study.sdrf.tsv"
    pairs = [label if isinstance(label, tuple) else (label, run) for label in labels]
    rows = [
        {"source name": f"s{index}", "comment[label]": label, "comment[data file]": f"{raw}.raw"}
        for index, (label, raw) in enumerate(pairs)
    ]
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


def test_sdrf_labels_the_reporter_columns_do_not_report_stop_the_conversion(tmp_path):
    """A TMT export with an SDRF of label-free samples writes no file."""
    with pytest.raises(ValueError, match="SDRF labels LFQ are not reporter channels"):
        _convert(tmp_path, [_psm_row()], sdrf_file=_sdrf(tmp_path, ["label free sample"]))
    assert not (tmp_path / "out").exists() or not any((tmp_path / "out").iterdir())


def test_sdrf_labels_of_some_reporter_channels_pass_the_check(tmp_path):
    """An SDRF may name fewer channels than the export reports, in any label spelling, and label runs it lacks otherwise."""
    sdrf = _sdrf(tmp_path, ["TMT126", "NT=TMT127N;AC=MS:1002763", ("label free sample", "other_run")])
    _check_sdrf(sdrf, ["Abundance 126", "Abundance 127N", "Abundance 127C"], {_RUN})


def test_a_run_the_sdrf_does_not_list_is_warned_about(tmp_path, caplog):
    """A run of the export that the SDRF lacks gets no run or sample row; the runs it lists are still checked."""
    _check_sdrf(_sdrf(tmp_path, ["TMT126"]), ["Abundance 126"], {_RUN, "unlisted_run"})
    assert "1 run(s) of the PSM export are not in the SDRF, so no run or sample row describes them: unlisted_run" in caplog.text


def test_an_sdrf_that_lists_none_of_the_runs_of_a_reporter_export_stops_the_conversion(tmp_path):
    """Its samples cannot be the channels; a label-free export only warns."""
    sdrf = _sdrf(tmp_path, ["TMT126"], run="other_run")
    with pytest.raises(ValueError, match=f"The SDRF lists none of the runs of the PSM export \\({_RUN}\\)"):
        _check_sdrf(sdrf, ["Abundance 126"], {_RUN})
    _check_sdrf(sdrf, ["Precursor Abundance"], {_RUN})


def test_an_sdrf_sample_named_na_lists_its_run(tmp_path, caplog):
    """A source name of NA is a sample, as the SDRF converter reads it: its run is listed, not missing."""
    sdrf = _sdrf(tmp_path, ["TMT126"])
    sdrf.write_text(sdrf.read_text().replace("s0", "NA"))
    _check_sdrf(sdrf, ["Abundance 126"], {_RUN})
    assert "not in the SDRF" not in caplog.text


def test_labels_of_an_sdrf_with_the_old_data_file_column_are_checked(tmp_path):
    """An SDRF naming its runs in ``comment[datafile]`` gets the same check of its labels."""
    sdrf = _sdrf(tmp_path, ["TMT131C"])
    sdrf.write_text(sdrf.read_text().replace("comment[data file]", "comment[datafile]"))
    with pytest.raises(ValueError, match="SDRF labels TMT131C are not reporter channels"):
        _check_sdrf(sdrf, ["Abundance 126"], {_RUN})


@pytest.mark.parametrize("labels", [None, ["TMT126"]], ids=["no sdrf", "sdrf"])
def test_runs_of_spectrum_file_need_no_file_id(tmp_path, labels):
    """The runs come from Spectrum File; File ID only joins InputFiles, which the pg file groups are read from."""
    row = {key: value for key, value in _psm_row().items() if key != "File ID"}
    sdrf = _sdrf(tmp_path, labels) if labels else None
    out = _convert(tmp_path, [{**row, "Spectrum File": f"{_RUN}.raw"}], sdrf_file=sdrf)
    assert read_view_table(out / "pd.psm.parquet").column("run_file_name").to_pylist() == [_RUN]


def test_file_id_is_needed_only_for_the_pg_file_groups(tmp_path):
    """Without InputFiles, the pg file groups take their runs through File ID; the psm view needs it not."""
    row = {key: value for key, value in _psm_row().items() if key != "File ID"}
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame([{**row, "Spectrum File": f"{_RUN}.raw"}]).to_csv(psms, sep="\t", index=False)
    ProteomeDiscovererConverter(tmp_path / "psm").convert(psms, output_prefix="pd")
    assert read_view_table(tmp_path / "psm" / "pd.psm.parquet").column("run_file_name").to_pylist() == [_RUN]
    with pytest.raises(ValueError, match="no column for file_id"):
        ProteomeDiscovererConverter(tmp_path / "pg").convert(psms, _proteins(tmp_path), output_prefix="pd")
    assert not any((tmp_path / "pg").iterdir())


def test_spectrum_file_suffixes_are_stripped_in_any_case(tmp_path):
    """A ``.RAW`` run is the run the SDRF lists as ``.raw``, in the psm and feature views as in the SDRF check."""
    out = _convert(tmp_path, [_psm_row(**{"Spectrum File": rf"E:\PD\{_RUN}.RAW"})], sdrf_file=_sdrf(tmp_path, ["TMT126"]))
    for view in ("psm", "feature"):
        assert read_view_table(out / f"pd.{view}.parquet").column("run_file_name").to_pylist() == [_RUN]


def test_export_without_runs_is_refused(tmp_path):
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame([_psm_row()]).to_csv(psms, sep="\t", index=False)
    with pytest.raises(ValueError, match="InputFiles"):
        ProteomeDiscovererConverter(tmp_path / "out").convert(psms)


def test_pg_has_one_row_per_quantified_channel_with_its_group_and_normalized_abundance(tmp_path):
    rows = pq.read_table(_convert(tmp_path, [_psm_row()]) / "pd.pg.parquet").to_pylist()

    assert len(rows) == 1
    row = rows[0]
    assert (row["label"], row["intensity"]) == ("TMT126", 100.0)
    assert row["grouped_runs"] == [_RUN]
    assert row["pg_accessions"] == ["P12345", "P99999"]
    assert row["anchor_protein"] == "P12345"
    assert row["peptide_counts"] == {"unique_sequences": 2, "total_sequences": 3}
    assert row["contaminant"] is False
    assert row["additional_intensities"] == [
        {"label": "TMT126", "intensities": [{"intensity_name": "normalized_abundance", "intensity_value": 90.0}]}
    ]


def test_identification_only_export_writes_pg_without_a_quantity_and_no_feature(tmp_path):
    psm = {k: v for k, v in _psm_row().items() if not k.startswith("Abundance") and k != "Intensity"}
    proteins = pd.read_csv(_proteins(tmp_path), sep="\t", dtype=str)
    proteins = proteins[[column for column in proteins.columns if not column.startswith("Abundance")]]
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame([{**psm, "Spectrum File": f"{_RUN}.raw"}]).to_csv(psms, sep="\t", index=False)
    proteins_file = tmp_path / "ids.txt"
    proteins.to_csv(proteins_file, sep="\t", index=False)
    out = tmp_path / "out"

    ProteomeDiscovererConverter(out).convert(psms, proteins_file, output_prefix="pd")

    assert not (out / "pd.feature.parquet").exists()
    row = pq.read_table(out / "pd.pg.parquet").to_pylist()[0]
    assert (row["label"], row["intensity"], row["grouped_runs"]) == ("LFQ", None, [_RUN])


@pytest.mark.parametrize(
    ("column", "expected"),
    [
        ("Abundance: F16: 127N, Sample, CORT 31h", ("Abundance", "F16", "TMT127N")),
        ("Abundance F16 127N Sample CORT 31h", ("Abundance", "F16", "TMT127N")),
        ("Abundance: F1: Sample", ("Abundance", "F1", None)),
        ("Abundances (Grouped): F1, 131", ("Abundances Grouped", "F1", "TMT131")),
        ("Abundances (Grouped): F1", ("Abundances Grouped", "F1", None)),
        ("Abundances Scaled F1 Sample", ("Abundances Scaled", "F1", None)),
        ("Abundances (Normalized): F2: 126, Control", ("Abundances Normalized", "F2", "TMT126")),
    ],
)
def test_abundance_column_spellings(column, expected):
    assert _abundance_columns([column]) == {column: expected}


@pytest.mark.parametrize(
    "column",
    ["Abundance Ratio: (F1, 127N) / (F1, 126)", "Abundances (Grouped): Treated", "Abundances Grouped CV in Percent CORT"],
)
def test_columns_that_are_no_file_group_abundance(column):
    assert _abundance_columns([column]) == {}


def test_grouped_abundance_is_used_only_without_the_per_file_one(tmp_path):
    proteins = pd.read_csv(_proteins(tmp_path), sep="\t", dtype=str).drop(
        columns=["Abundance F1 126 Sample CORT", "Abundance F1 127N Sample CORT", "Abundances Normalized F1 126 Sample CORT"]
    )
    proteins["Abundances (Grouped): F1, 126"] = "55"
    proteins_file = tmp_path / "grouped.txt"
    proteins.to_csv(proteins_file, sep="\t", index=False)
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame([_psm_row()]).to_csv(psms, sep="\t", index=False)
    out = tmp_path / "out"

    ProteomeDiscovererConverter(out).convert(psms, proteins_file, input_files=_input_files(tmp_path), output_prefix="pd")

    row = pq.read_table(out / "pd.pg.parquet").to_pylist()[0]
    assert (row["label"], row["intensity"]) == ("TMT126", 55.0)


def test_convert_under_a_limit_too_low_says_what_it_needs(tmp_path, process_memory):
    """Under a --max-memory below the estimate of its peak, the conversion stops before it writes a view, saying what it needs."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    psms = tmp_path / "PSMs.txt"
    pd.DataFrame([_psm_row()]).to_csv(psms, sep="\t", index=False)
    out = tmp_path / "out"

    result = CliRunner().invoke(
        convert,
        [
            "proteome-discoverer",
            "--psm-file",
            str(psms),
            "--input-files",
            str(_input_files(tmp_path)),
            "--output-folder",
            str(out),
            "--max-memory",
            "300MB",
        ],
    )

    assert result.exit_code == 1
    assert re.search(r"--max-memory 300MB is too low: this input needs about \d+MB$", result.output.strip())
    assert not list(out.iterdir())


def test_a_gzipped_export_needs_the_buffers_duckdb_reads_it_through(tmp_path, process_memory):
    """DuckDB reads a gzipped export through buffers of a size of their own, which the estimate holds."""
    from click.testing import CliRunner

    from qpx.cli.convert import convert

    needs = []
    for psms in (tmp_path / "PSMs.txt", tmp_path / "PSMs.txt.gz"):
        pd.DataFrame([_psm_row()]).to_csv(psms, sep="\t", index=False)
        result = CliRunner().invoke(
            convert,
            [
                "proteome-discoverer",
                "--psm-file",
                str(psms),
                "--input-files",
                str(_input_files(tmp_path)),
                "--output-folder",
                str(tmp_path / psms.name.replace(".", "_")),
                "--max-memory",
                "300MB",
            ],
        )
        assert result.exit_code == 1
        needs.append(int(re.search(r"this input needs about (\d+)MB$", result.output.strip()).group(1)))
    assert needs[1] - needs[0] >= 400


def test_input_files_without_its_columns_is_rejected(tmp_path):
    """An InputFiles file without the 'File ID' and 'File Name' columns stops the conversion, naming the file."""
    psms = tmp_path / "PSMs.txt"
    pd.DataFrame([_psm_row()]).to_csv(psms, sep="\t", index=False)
    input_files = tmp_path / "InputFiles.txt"
    input_files.write_text("F1\tPEV_1\n", encoding="utf-8")

    with pytest.raises(ValueError, match="has no 'File ID' and 'File Name' columns"):
        ProteomeDiscovererConverter(tmp_path / "out").convert(psms, input_files=input_files)
