"""``qpxc migrate`` writes what the older files of one producer hold as a conversion writes it now."""

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from qpx.core.data.identity import derive_id
from qpx.transforms.migrate import migrate_dataset
from qpx.writers import FeatureWriter, PepMapWriter, PgWriter, PsmWriter
from tests.conftest import make_feature_record, make_pg_record, make_psm_record

VIEWS = {
    "feature": (FeatureWriter, make_feature_record),
    "pepmap": (PepMapWriter, lambda: {"sequence": "PEPTIDEK", "peptidoform": "PEPTIDEK", "is_unique": True}),
    "pg": (PgWriter, make_pg_record),
    "psm": (PsmWriter, make_psm_record),
}


def _migrated_twice(source, view):
    """The migrated rows of the *source* dataset, which a second migration leaves as they are."""
    first, second = source.with_name("migrated"), source.with_name("again")
    migrate_dataset(source, first)
    migrate_dataset(first, second)
    rows, again = (pq.read_table(folder / f"exp.{view}.parquet").to_pylist() for folder in (first, second))
    assert again == rows
    return rows


def _migrated(tmp_path, creator, view, *rows):
    """The migrated *rows* of a *creator* file, each given by the fields in which it is not the default record."""
    writer_class, record = VIEWS[view]
    (tmp_path / "old").mkdir()
    with writer_class(tmp_path / "old" / f"exp.{view}.parquet", creator=creator) as writer:
        writer.write_batch([{**record(), **fields} for fields in rows])
    return _migrated_twice(tmp_path / "old", view)


def _migrated_from_1_0(tmp_path, creator, view, rows):
    """The migrated *rows* of a file QPX 1.0 wrote, without an identity in its rows and footer."""
    (tmp_path / "old").mkdir()
    footer = {b"qpx_version": b"1.0.2", b"creator": creator}
    pq.write_table(pa.Table.from_pylist(rows).replace_schema_metadata(footer), tmp_path / "old" / f"exp.{view}.parquet")
    return _migrated_twice(tmp_path / "old", view)


def _score(name, value, higher_better=False):
    return {"score_name": name, "score_value": value, "higher_better": higher_better}


def _params(**values):
    return [{"cv_name": name, "cv_value": value} for name, value in values.items()]


def _quantities(label="LFQ", **values):
    return {"label": label, "intensities": [{"intensity_name": name, "intensity_value": value} for name, value in values.items()]}


def _intensities(**values):
    return [{"label": label, "intensity": value} for label, value in values.items()]


@pytest.mark.parametrize("creator", ["andes", "diann", "quantms-msstats"])
def test_a_zero_quantity_of_a_feature_is_no_quantity(tmp_path, creator):
    """A tool's 0 says that it did not quantify the label; a count of 0 is a count."""
    fields = {
        "intensities": _intensities(TMT126=0.0, TMT127N=5.0),
        "additional_intensities": [_quantities("TMT126", ms1_area=0.0), _quantities("TMT127N", ms1_area=0.0, spectral_count=0.0)],
    }
    (row,) = _migrated(tmp_path, creator, "feature", fields)

    assert row["intensities"] == _intensities(TMT126=None, TMT127N=5.0)
    assert row["additional_intensities"] == [_quantities("TMT127N", spectral_count=0.0)]


def test_a_zero_quantity_of_a_protein_group_is_no_quantity(tmp_path):
    fields = {
        "intensities": _intensities(LFQ=0.0),
        "additional_intensities": [_quantities(maxlfq=0.0)],
        "cv_params": _params(quantification_method="PG.Quantity", x="1"),
    }
    (row,) = _migrated(tmp_path, "diann", "pg", fields)

    assert (row["label"], row["intensity"], row["additional_intensities"]) == ("LFQ", None, None)
    assert row["cv_params"] == _params(x="1")


@pytest.mark.parametrize(
    ("creator", "view", "old", "new"),
    [
        ("diann", "pg", "lfq", "maxlfq"),
        ("maxquant", "pg", "lfq", "lfq"),
        ("maxquant", "pg", "corrected_reporter_intensity", "reporter_intensity_corrected"),
        ("maxquant", "feature", "corrected_reporter_intensity", "reporter_intensity_corrected"),
    ],
)
def test_an_intensity_takes_its_current_name(tmp_path, creator, view, old, new):
    fields = {"intensities": _intensities(TMT126=5.0), "additional_intensities": [_quantities("TMT126", **{old: 2.0})]}
    (row,) = _migrated(tmp_path, creator, view, fields)

    assert row["additional_intensities"] == [_quantities("TMT126", **{new: 2.0})]


def test_a_diann_feature_without_a_protein_has_no_anchor(tmp_path):
    """QPX before 1.1.2 wrote a blank as the anchor of a precursor for which DIA-NN names no protein."""
    (row,) = _migrated(tmp_path, "diann", "feature", {"anchor_protein": "", "pg_accessions": None})

    assert row["anchor_protein"] is None


def test_the_diann_precursors_without_a_protein_are_no_group(tmp_path):
    """QPX 1.0 wrote them as one, with a blank accession."""
    blank = {"anchor_protein": "", "pg_accessions": [""], "pg_names": None}
    (row,) = _migrated(tmp_path, "diann", "pg", blank, {"anchor_protein": "P1", "pg_accessions": ["P1"]})

    assert row["pg_accessions"] == ["P1"]


def test_a_diann_group_of_decoys_is_a_decoy(tmp_path):
    """QPX 1.0.2 called every protein group a target."""
    groups = [["DECOY_P1", "DECOY_P2"], ["DECOY_P1", "P2"]]
    rows = _migrated(tmp_path, "diann", "pg", *({"pg_accessions": members, "anchor_protein": members[0]} for members in groups))

    assert [row["is_decoy"] for row in rows] == [True, False]


@pytest.mark.parametrize("creator", ["diann", "fragpipe", "openms-consensus", "quantms"])
def test_a_group_with_a_contaminant_is_one(tmp_path, creator):
    """Older conversions left contaminant null or false; an accession can also have lost its marker."""
    groups = [(["CONTAM_P1", "P2"], None), (["Cont_P3"], False), (["P4"], True), (["P5"], None)]
    rows = _migrated(
        tmp_path,
        creator,
        "pg",
        *({"pg_accessions": members, "anchor_protein": members[0], "contaminant": flag} for members, flag in groups),
    )

    assert [row["contaminant"] for row in rows] == [True, True, True, False]


def test_a_maxquant_group_does_not_count_its_peptides_as_features(tmp_path):
    """MaxQuant reports no feature counts: QPX before 1.4.0 repeated the peptide counts there."""
    fields = {
        "peptide_counts": {"unique_sequences": 3, "total_sequences": 5},
        "feature_counts": {"unique_features": 3, "total_features": 5},
    }
    (row,) = _migrated(tmp_path, "maxquant", "pg", fields)

    assert (row["peptide_counts"], row["feature_counts"]) == (fields["peptide_counts"], None)


def test_a_maxquant_psm_takes_the_current_site_score_and_no_zero_purity(tmp_path):
    def modifications(name):
        scores = [_score(name, 0.9, True)]
        positions = [{"position": 1, "amino_acid": "S", "scores": scores}, {"position": 5, "amino_acid": "T", "scores": None}]
        return [{"name": "Phospho", "accession": "UNIMOD:21", "positions": positions}]

    rows = [
        {
            "scan": [number],
            "additional_scores": [_score("andromeda_score", 80.0, True), _score("parent_ion_fraction", purity, True)],
        }
        for number, purity in enumerate((0.0, 0.7), 1)
    ]
    rows[0].update(
        sequence="SAMPTK", peptidoform="S[UNIMOD:21]AMPT[UNIMOD:21]K", modifications=modifications("phospho_sty_probability")
    )
    first, second = _migrated(tmp_path, "maxquant", "psm", *rows)

    assert first["modifications"] == modifications("localization_probability")
    assert first["additional_scores"] == [_score("andromeda_score", 80.0, True)]
    assert second["additional_scores"] == rows[1]["additional_scores"]


def test_a_precursor_keeps_its_feature_of_each_fragpipe_experiment(tmp_path):
    """QPX 1.0 wrote the experiment, which is part of the identity as quantification_unit_id, only as run_file_name."""
    fields = ("sequence", "peptidoform", "charge", "is_decoy", "scan")
    row = {field: make_feature_record()[field] for field in fields}
    experiments = ["Mock", "WT"]
    rows = _migrated_from_1_0(tmp_path, "fragpipe", "feature", [{**row, "run_file_name": name} for name in experiments])

    assert [row["quantification_unit_id"] for row in rows] == experiments


def test_fragpipe_spectral_counts_are_intensities(tmp_path):
    """QPX before 1.4.0 wrote them as a score and as the counts of features, which FragPipe does not report."""
    fields = {
        "intensities": _intensities(LFQ=5.0),
        "additional_intensities": [_quantities(maxlfq=4.0)],
        "additional_scores": [_score("spectral_count", 7.0, True)],
        "feature_counts": {"unique_features": 6, "total_features": 7},
    }
    counted, uncounted = _migrated(
        tmp_path,
        "fragpipe",
        "pg",
        fields,
        # A report without the columns.
        {**fields, "anchor_protein": "P2", "pg_accessions": ["P2"], "additional_scores": None},
    )

    assert counted["additional_intensities"] == [_quantities(maxlfq=4.0, spectral_count=7.0, unique_spectral_count=6.0)]
    assert uncounted["additional_intensities"] == [_quantities(maxlfq=4.0)]
    assert [(row["additional_scores"], row["feature_counts"]) for row in (counted, uncounted)] == [(None, None)] * 2


def test_an_imputed_spectronaut_feature_was_not_identified_in_its_run(tmp_path):
    rows = [
        {
            "peptidoform": peptidoform,
            "sequence": peptidoform,
            "intensities": _intensities(LFQ=5.0),
            "id_run_file_name": "run_01",
            "cv_params": _params(**params),
        }
        for peptidoform, params in (
            ("AAK", {"is_imputed": "true", "x": "1"}),
            ("CCK", {"is_imputed": "false"}),
            ("DDK", {"x": "1"}),
        )
    ]
    migrated = _migrated(tmp_path, "spectronaut", "feature", *rows)

    fields = ("identification_type", "id_run_file_name", "imputed_labels", "cv_params")
    assert [tuple(row[field] for field in fields) for row in migrated] == [
        ("transferred", None, ["LFQ"], _params(x="1")),
        ("direct", "run_01", None, None),
        (None, "run_01", None, _params(x="1")),
    ]


def test_an_mzidentml_psm_states_its_rank_and_threshold(tmp_path):
    """QPX before 1.4.0 left out the rank 1 and the passed threshold, and wrote the others as cv_params."""
    rows = [
        {"scan": [number], "additional_scores": scores, "cv_params": params}
        for number, (scores, params) in enumerate(
            [
                ([_score("xi_score", 9.0, True)], _params(rank="2", pass_threshold="false", start="7")),
                (None, None),
            ],
            1,
        )
    ]
    first, second = _migrated(tmp_path, "mzidentml", "psm", *rows)

    assert (first["pass_threshold"], second["pass_threshold"]) == (False, True)
    assert first["additional_scores"] == [_score("xi_score", 9.0, True), _score("rank", 2.0)]
    assert second["additional_scores"] == [_score("rank", 1.0)]
    assert (first["cv_params"], second["cv_params"]) == (_params(start="7"), None)


def test_an_mzidentml_run_is_no_windows_path(tmp_path):
    """QPX 1.0 took the whole location of a spectra file on Windows for its name."""
    row = {"sequence": "PEPTIDEK", "peptidoform": "PEPTIDEK", "charge": 2, "run_file_name": r"C:\data\run 01", "scan": [1]}
    (row,) = _migrated_from_1_0(tmp_path, "mzidentml", "psm", [{**row, "is_decoy": False, "calculated_mz": 500.0}])
    assert row["run_file_name"] == "run 01"


def test_the_p_value_of_an_mzidentml_psm_is_no_error_probability(tmp_path):
    """QPX before 1.4.0 read both the PEP and the PSM-level p-value as the PEP, whichever came first, and kept both as scores."""
    p_value, pep = _score("psm_level_p_value", 0.03), _score("percolator_pep", 0.01)
    cases = [([p_value], 0.03), ([p_value, pep], 0.03), ([pep, p_value], 0.01)]
    rows = [
        {"scan": [number], "posterior_error_probability": value, "additional_scores": scores}
        for number, (scores, value) in enumerate(cases, 1)
    ]

    assert [row["posterior_error_probability"] for row in _migrated(tmp_path, "mzidentml", "psm", *rows)] == [None, 0.01, 0.01]


@pytest.mark.parametrize("creator", ["mzidentml", "quantms"])
def test_an_error_rate_is_better_when_lower(tmp_path, creator):
    """QPX before 1.4.0 called every score it did not know higher-is-better."""
    directions = {"mascot_expectation_value": False, "openms_target_decoy_psm_q_value": False, "mascot_score": True, "d": None}
    fields = {
        "additional_scores": [_score(name, 1.0, True) for name in directions],
        "modifications": [
            {
                "name": "Phospho",
                "accession": "UNIMOD:21",
                "positions": [{"position": 5, "amino_acid": "T", "scores": [_score("phosphors_p_value", 0.1, True)]}],
            }
        ],
        "peptidoform": "PEPTT[UNIMOD:21]DEK",
        "sequence": "PEPTTDEK",
    }
    (row,) = _migrated(tmp_path, creator, "psm", fields)

    assert {score["score_name"]: score["higher_better"] for score in row["additional_scores"]} == directions | (
        {"rank": False} if creator == "mzidentml" else {}
    )
    assert row["modifications"][0]["positions"][0]["scores"] == [_score("phosphors_p_value", 0.1)]


@pytest.mark.parametrize("old", ["PEPTM[UNIMOD:35]K", "PEPTM[UNIMOD:35]K-[UNIMOD:2]"])
def test_an_mzidentml_peptidoform_has_its_c_terminal_modification(tmp_path, old):
    """QPX 1.0 had it in the modifications only."""
    modifications = [
        {"name": name, "accession": accession, "positions": [{"position": position, "amino_acid": residue, "scores": None}]}
        for name, accession, position, residue in [("Amidated", "UNIMOD:2", 7, None), ("Oxidation", "UNIMOD:35", 5, "M")]
    ]
    fields = {"sequence": "PEPTMK", "peptidoform": old, "modifications": modifications}
    (row,) = _migrated(tmp_path, "mzidentml", "psm", fields)

    assert row["peptidoform"] == "PEPTM[UNIMOD:35]K-[UNIMOD:2]"
    assert row["modifications"] == modifications


def test_mzidentml_psms_without_ids_all_stay(tmp_path):
    """QPX 1.0 wrote no psm_id. Its rows do not tell which partner a cross-linked peptide has, so two can hold one composite."""
    fields = ("sequence", "peptidoform", "charge", "is_decoy", "run_file_name", "scan")
    row = {field: make_psm_record()[field] for field in fields}
    rows = _migrated_from_1_0(tmp_path, "mzidentml", "psm", [row, row, {**row, "scan": [2]}])

    assert [row["scan"] for row in rows] == [[1001], [1001], [2]]
    assert [row["psm_id"] for row in rows] == [derive_id(["run_01", position]) for position in range(3)]


@pytest.mark.parametrize(
    ("view", "proteins", "is_decoy"),
    [
        ("psm", {"protein_accessions": ["DECOY_P1", "P2"]}, False),
        ("psm", {"protein_accessions": ["DECOY_P1", "P2_rev"]}, True),
        ("psm", {"protein_accessions": None}, True),
        ("feature", {"pg_accessions": [{"accession": "P2"}]}, False),
        ("feature", {"pg_accessions": [{"accession": "DECOY_P1"}]}, True),
        # The proteins of a feature without a group.
        ("feature", {"pg_accessions": None, "pg_positions": [{"protein_accession": "P2", "start": 1, "end": 8}]}, False),
    ],
)
def test_an_openms_peptide_of_a_target_protein_is_no_decoy(tmp_path, view, proteins, is_decoy):
    """OpenMS calls a peptide of a target and a decoy target+decoy, which QPX before 1.1.6 took for a decoy."""
    (row,) = _migrated(tmp_path, "openms-consensus", view, {"is_decoy": True, **proteins})

    assert row["is_decoy"] is is_decoy


@pytest.mark.parametrize("moved", [False, True], ids=["converted", "migrated by QPX 1.4.0"])
def test_an_openms_psm_has_no_qvalue_beside_that_of_its_peptide(tmp_path, moved):
    """Under peptide-level FDR, Percolator gives every PSM of a peptide but the best a q-value of 1."""

    def fields(qvalue, *scores):
        return (
            {"qvalue": qvalue, "additional_scores": scores}
            if moved
            else {"additional_scores": [_score("q-value", qvalue), *scores]}
        )

    peptide = _score("peptide_qvalue", 0.001)
    rows = _migrated(tmp_path, "openms-consensus", "psm", fields(1.0, peptide), {"scan": [2], **fields(0.25)})

    assert [(row["qvalue"], row["additional_scores"]) for row in rows] == [(None, [peptide]), (0.25, [])]


def test_an_openms_peptide_has_the_modifications_of_its_peptidoform(tmp_path):
    """QPX 1.1.0 left the column null."""
    peptidoforms = {"PEPTIDER": "PEPTIDER", "PEPTCK": "[UNIMOD:737]-PEPTC[UNIMOD:4]K"}
    rows = [{"sequence": key, "peptidoform": value, "modifications": None} for key, value in peptidoforms.items()]
    plain, modified = _migrated(tmp_path, "openms-consensus", "feature", *rows)

    assert plain["modifications"] is None
    assert modified["modifications"] == [
        {"name": "TMT6plex", "accession": "UNIMOD:737", "positions": [{"position": 0, "amino_acid": None, "scores": None}]},
        {"name": "Carbamidomethyl", "accession": "UNIMOD:4", "positions": [{"position": 5, "amino_acid": "C", "scores": None}]},
    ]


@pytest.mark.parametrize(
    ("accessions", "old", "is_decoy"),
    [
        (["REV_P12345"], False, True),
        (["P12345-DECOY"], False, True),
        # A decoy that shares the accession of its target.
        (["P12345"], True, True),
        (["P12345", "Q67890-DECOY"], True, False),
        (["REV1_HUMAN"], False, False),
    ],
)
def test_an_mzidentml_psm_is_a_decoy_if_all_its_proteins_are(tmp_path, accessions, old, is_decoy):
    """QPX before 1.4.0 took a PSM of a target and a decoy for a decoy."""
    (row,) = _migrated(tmp_path, "mzidentml", "psm", {"protein_accessions": accessions, "is_decoy": old, "pass_threshold": None})

    assert row["is_decoy"] is is_decoy


def test_an_mzidentml_group_with_a_decoy_is_one(tmp_path):
    """QPX before 1.4.0 knew three prefixes, not the markers REV_, XXX_ and -DECOY."""
    groups = [["REV_P12345"], ["XXX_P12345", "P67890"], ["P12345-DECOY"], ["P12345"], ["REV1_HUMAN"]]
    rows = _migrated(
        tmp_path,
        "mzidentml",
        "pg",
        *({"anchor_protein": group[0], "pg_accessions": group, "is_decoy": False} for group in groups),
    )

    assert [row["is_decoy"] for row in rows] == [True, True, True, False, False]


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("DECOY_REV_tr|Q9UEK9|Q9UEK9_CON-HUMAN", "REV_Q9UEK9"),
        ("DECOY_P12345-DECOY", "P12345-DECOY"),
        ("DECOY_P12345", "DECOY_P12345"),
    ],
)
def test_an_mzidentml_decoy_has_one_marker(tmp_path, old, new):
    """QPX 1.4.0 put DECOY_ before the marker of the search engine."""
    for view in ("pepmap", "psm"):
        (tmp_path / view).mkdir()
    (psm,) = _migrated(
        tmp_path / "psm", "mzidentml", "psm", {"protein_accessions": [old], "is_decoy": True, "pass_threshold": True}
    )
    (peptide,) = _migrated(tmp_path / "pepmap", "mzidentml", "pepmap", {"pg_accessions": [{"accession": old}]})
    (group,) = _migrated(tmp_path, "mzidentml", "pg", {"anchor_protein": old, "pg_accessions": [old], "is_decoy": True})

    assert (psm["protein_accessions"], group["anchor_protein"], group["pg_accessions"]) == ([new], new, [new])
    assert [member["accession"] for member in peptide["pg_accessions"]] == [new]


def _proteins(view, *names):
    """The fields of a *view* row that name the proteins *names*."""
    if view == "psm":
        return {"protein_accessions": [*names]}
    if view == "pg":
        listed = {"pg_accessions": [*names], "pg_names": [name.replace("P", "sp|P") for name in names]}
        return {"anchor_protein": names[0], **listed, "peptides": [{"protein_name": name, "peptide_count": 1} for name in names]}
    members = [{"accession": name, "start": None, "end": None, "pre": None, "post": None} for name in names]
    return {"anchor_protein": names[0], "pg_accessions": members}


def _in_run(view, run):
    return {"grouped_runs": [run]} if view == "pg" else {"run_file_name": run}


@pytest.mark.parametrize(
    ("creator", "view", "marker"),
    [("cdap", "feature", "XXX_"), ("cdap", "psm", "XXX_"), ("cdap", "pg", "XXX_"), ("diann", "feature", "DECOY_")],
)
def test_a_decoy_does_not_share_the_accession_of_its_target(tmp_path, creator, view, marker):
    """Conversions of CDAP took the marker off up to QPX 1.4.0, and those of DIA-NN before 1.1.6 wrote the target's group."""
    old = [("P1", False), ("P1", True), (f"{marker}P2", True)]
    fields = ({"is_decoy": decoy, **_in_run(view, f"run_{i}"), **_proteins(view, name)} for i, (name, decoy) in enumerate(old))
    rows = _migrated(tmp_path, creator, view, *fields)

    new = [_proteins(view, name) for name in ("P1", f"{marker}P1", f"{marker}P2")]
    assert [{column: row[column] for column in new[0]} for row in rows] == new


@pytest.mark.parametrize("view", ["feature", "pg"])
def test_a_maxquant_target_has_no_reversed_protein(tmp_path, view):
    """MaxQuant lists a reversed protein that holds a target peptide in its group, and QPX up to 1.4.0 kept it there."""
    old = [(("P1", "REV__P2"), False), (("REV__P1", "REV__P2"), True), (("REV__P3",), False)]
    fields = ({"is_decoy": decoy, **_in_run(view, f"run_{i}"), **_proteins(view, *names)} for i, (names, decoy) in enumerate(old))
    rows = _migrated(tmp_path, "maxquant", view, *fields)

    new = [_proteins(view, *names) for names in (("P1",), ("REV__P1", "REV__P2"), ("REV__P3",))]
    assert [{column: row[column] for column in new[0]} for row in rows] == new


@pytest.mark.parametrize("view", ["feature", "psm"])
def test_a_cdap_peptide_has_the_accession_and_the_mass_of_its_label(tmp_path, view):
    """QPX before 1.3.0 gave TMTpro the accession of iTRAQ8plex and iTRAQ4plex a mass 162.11 Da too low."""
    label = {"name": "iTRAQ8plex", "accession": "UNIMOD:730", "positions": [{"position": 0, "amino_acid": None, "scores": None}]}
    rows = _migrated(
        tmp_path,
        "cdap",
        view,
        {"peptidoform": "[UNIMOD:730]-PEPTIDER", "sequence": "PEPTIDER", "modifications": [label], "calculated_mz": 630.8414},
        {"peptidoform": "[UNIMOD:214]-PEPTIDER", "sequence": "PEPTIDER", "charge": 1, "calculated_mz": 938.4578},
    )

    assert [(row["peptidoform"], round(row["calculated_mz"], 3)) for row in rows] == [
        ("[UNIMOD:2016]-PEPTIDER", 630.841),
        ("[UNIMOD:214]-PEPTIDER", 1100.57),
    ]
    assert [(entry["name"], entry["accession"]) for entry in rows[0]["modifications"]] == [("TMTpro", "UNIMOD:2016")]


@pytest.mark.parametrize("creator", ["diann", "spectronaut"])
def test_a_modification_of_a_wrong_mass_gets_its_own(tmp_path, creator):
    """QPX before 1.3.0 gave Cysteinyl the mass of TMT6plex: 110.16 Da more. A mass declared in a DIA-NN log stays."""
    peptidoforms = {"PEPTC[UNIMOD:312]K": 452.244, "PEPTC[UNIMOD:312]K[Declared]": 460.0, "PEPTC[UNIMOD:4]K": 480.0}
    rows = [{"peptidoform": key, "sequence": "PEPTCK", "charge": 2, "calculated_mz": mz} for key, mz in peptidoforms.items()]
    migrated = _migrated(tmp_path, creator, "feature", *rows)

    assert [round(row["calculated_mz"], 3) for row in migrated] == [397.165, 460.0, 480.0]


@pytest.mark.parametrize("prefix", ["^", ""], ids=["converted", "migrated by QPX 1.4.0"])
def test_a_diann_library_decoy_has_the_mass_and_the_sites_of_its_peptidoform(tmp_path, prefix):
    """QPX before 1.4.0 read the ^ of a library decoy as a residue: no mass, and sites one position off."""
    site = {"name": "Oxidation", "accession": "UNIMOD:35", "positions": [{"position": 6, "amino_acid": "K", "scores": None}]}
    fields = {
        "sequence": "MEPSMK",
        "modifications": [site],
        "calculated_mz": None,
        "observed_mz": None,
        "is_library_decoy": not prefix,
    }
    (row,) = _migrated(tmp_path, "diann", "feature", {"is_decoy": True, "peptidoform": f"{prefix}MEPSM[UNIMOD:35]K", **fields})

    assert (row["peptidoform"], round(row["calculated_mz"], 3)) == ("MEPSM[UNIMOD:35]K", 369.662)
    ((position,),) = [entry["positions"] for entry in row["modifications"]]
    assert (position["position"], position["amino_acid"]) == (5, "M")


@pytest.mark.parametrize(("name", "accession", "mz"), [("Oxidation", "UNIMOD:35", 369.662), ("Unknown", None, None)])
def test_a_converted_diann_library_decoy_keeps_the_scores_of_its_sites(tmp_path, name, accession, mz):
    """QPX since 1.4.0 leaves a library decoy without a mass only if one of its modifications has none."""
    site = {"position": 5, "amino_acid": "M", "scores": [_score("localization_probability", 0.5, True)]}
    fields = {
        "sequence": "MEPSMK",
        "peptidoform": f"MEPSM[{accession or name}]K",
        "modifications": [{"name": name, "accession": accession, "positions": [site]}],
        "calculated_mz": mz,
    }
    (row,) = _migrated(tmp_path, "diann", "feature", {"is_decoy": True, "is_library_decoy": True, **fields})

    assert row["modifications"] == fields["modifications"]


@pytest.mark.parametrize(("creator", "view"), [("maxquant", "feature"), ("maxquant", "psm"), ("spectronaut", "feature")])
def test_a_modification_name_with_parentheses_is_one_modification(tmp_path, creator, view):
    """QPX before 1.3.0 read GlyGly (K) as GlyGly [K and a residue, so the sites after it were one position off."""

    def modification(name, accession, position, amino_acid, probability=None):
        scores = [_score("localization_probability", probability, True)] if probability else None
        return {
            "name": name,
            "accession": accession,
            "positions": [{"position": position, "amino_acid": amino_acid, "scores": scores}],
        }

    def candidate(position, assigned):
        values = {"probability": 0.5, "assigned": assigned, "mass_delta": 79.966331, "alternative_group": 1, "scores": None}
        return {"position": position, "amino_acid": "ST"[position - 5], "name": "Phospho", "accession": "UNIMOD:21", **values}

    old = {
        # The probability is that of T6, which the site was taken for.
        "modifications": [modification("GlyGly [K", None, 3, "K"), modification("Phospho", "UNIMOD:21", 6, "S", 0.5)],
        "modification_candidates": [candidate(5, False), candidate(6, True)],
    }
    # Only the psm view kept the brackets in the peptidoform.
    name = "GlyGly [K]" if view == "psm" else "GlyGly (K)"
    (row,) = _migrated(tmp_path, creator, view, {"sequence": "AAKPSTK", "peptidoform": f"AAK[{name}]PS[UNIMOD:21]TK", **old})

    assert row["peptidoform"] == "AAK[UNIMOD:121]PS[UNIMOD:21]TK"
    assert row["modifications"] == [modification("GG", "UNIMOD:121", 3, "K"), modification("Phospho", "UNIMOD:21", 5, "S")]
    assert [entry["assigned"] for entry in row["modification_candidates"]] == [True, False]
