"""Top-down (prsm and proteoform_composition) view tests."""

import pyarrow.parquet as pq

from qpx.core.data import ProteoformCompositionSchema, PrsmSchema
from qpx.core.data.identity import derive_composite_id
from qpx.writers import ProteoformCompositionWriter, PrsmWriter


def _td_id(protein="P02313", sequence="MPKRK", start=1, end=5, signature="", grouped_runs=("run_01",), label=None):
    """The proteoform composition id a writer derives for a composition, as the schema declares it."""
    return derive_composite_id(
        {
            "protein_accession": protein,
            "sequence": sequence,
            "protein_start": start,
            "protein_end": end,
            "modification_signature": signature,
            "grouped_runs": list(grouped_runs),
            "label": label,
        },
        ProteoformCompositionSchema.identity_composite,
    )


def make_td_record(**overrides):
    """A valid proteoform_composition row."""
    values = {
        "proteoform_composition_id": _td_id(),
        "sequence": "MPKRK",
        "peptidoform": "MPKRK",
        "modifications": None,
        "modification_signature": "",
        "protein_accession": "P02313",
        "protein_start": 1,
        "protein_end": 5,
        "prev_amino_acid": None,
        "next_amino_acid": None,
        "n_terminal_form": None,
        "mass_shifts": None,
        "proteoform_mass": None,
        "proteoform_qvalue": 0.001,
        "psm_count": 3,
        "is_decoy": False,
        "grouped_runs": ["run_01"],
        "label": None,
        "intensity": 1.5e9,
        "proteo_cluster_id": 33,
        "prot_id": 6,
        "additional_intensities": [],
        "additional_scores": [],
        "cv_params": [],
    }
    values.update(overrides)
    return values


def _prsm(proteoform_composition_id, **overrides):
    """A valid prsm row for *proteoform_composition_id*."""
    values = {
        "proteoform_composition_id": proteoform_composition_id,
        "run_file_name": "run_01",
        "scan": [42],
        "sequence": "MPKRK",
        "peptidoform": "MPKRK",
        "modification_signature": "",
        "precursor_mass": 600.3,
        "protein_accessions": ["P02313"],
        "protein_start": 1,
        "protein_end": 5,
        "is_decoy": False,
    }
    values.update(overrides)
    return values


def test_schemas_declare_the_top_down_fields():
    """The views carry the intact-proteoform fields and nothing of the bottom-up psm view."""
    prsm = {field.name for field in PrsmSchema.get_arrow_schema()}
    for name in (
        "prsm_id",
        "proteoform_composition_id",
        "precursor_mass",
        "n_terminal_form",
        "mass_shifts",
        "protein_start",
        "modification_signature",
    ):
        assert name in prsm
    assert "psm_id" not in prsm

    td = {field.name for field in ProteoformCompositionSchema.get_arrow_schema()}
    for name in (
        "proteoform_composition_id",
        "peptidoform",
        "mass_shifts",
        "proteoform_qvalue",
        "grouped_runs",
        "intensity",
        "modification_signature",
    ):
        assert name in td


def test_writers_round_trip_and_link(tmp_path):
    """A PrSM and its proteoform keep the id the schema derives, and strict validation accepts the link."""
    import qpx

    td_id = _td_id()
    with ProteoformCompositionWriter(tmp_path / "exp.proteoform_composition.parquet") as writer:
        writer.write_batch([make_td_record(proteoform_composition_id=td_id)])
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch([_prsm(td_id)])

    table = pq.read_table(tmp_path / "exp.proteoform_composition.parquet")
    assert table.column("proteoform_composition_id").to_pylist() == [td_id]
    prsm = pq.read_table(tmp_path / "exp.prsm.parquet")
    assert prsm.column("proteoform_composition_id").to_pylist() == [td_id]
    assert prsm.column("prsm_id").null_count == 0

    ds = qpx.open_dataset(str(tmp_path))
    try:
        assert ds.validate(["prsm", "proteoform_composition"], strict=True)["prsm"].is_valid
    finally:
        ds.close()


def _shift(left, right, mass=28.0313, name="Dimethyl", accession="UNIMOD:36"):
    """A mass shift over a 1-based residue range, with the alteration that explains it."""
    return {
        "left_bp_pos": left,
        "right_bp_pos": right,
        "shift": mass,
        "alterations": [
            {
                "left_bp_pos": left,
                "right_bp_pos": right,
                "alteration_type": "Variable",
                "mass": mass,
                "original_amino_acid": "Lysine",
                "modified_amino_acid": "Lysine",
                "modification_name": name,
                "modification_accession": accession,
            }
        ],
    }


def test_proteoform_composition_identity_ignores_localisation_ranges(tmp_path):
    """Two spectra that localise one modification differently are one proteoform, and one id."""
    modification = {"name": "Dimethyl", "accession": "UNIMOD:36", "positions": []}
    pid = _td_id(sequence="AKPEP", end=5, signature="UNIMOD:36")
    localised = make_td_record(
        proteoform_composition_id=pid,
        sequence="AKPEP",
        peptidoform="AK[UNIMOD:36]PEP",
        protein_end=5,
        modification_signature="UNIMOD:36",
        modifications=[modification],
        mass_shifts=[_shift(2, 2)],
    )
    ambiguous = make_td_record(
        proteoform_composition_id=pid,
        sequence="AKPEP",
        peptidoform="AKP[UNIMOD:36]EP",
        protein_end=5,
        modification_signature="UNIMOD:36",
        modifications=[modification],
        mass_shifts=[_shift(2, 3)],
    )
    for name, record in (("localised", localised), ("ambiguous", ambiguous)):
        with ProteoformCompositionWriter(tmp_path / f"{name}.proteoform_composition.parquet") as writer:
            writer.write_batch([record])
    localised_id = (
        pq.read_table(tmp_path / "localised.proteoform_composition.parquet").column("proteoform_composition_id")[0].as_py()
    )
    ambiguous_id = (
        pq.read_table(tmp_path / "ambiguous.proteoform_composition.parquet").column("proteoform_composition_id")[0].as_py()
    )
    assert localised_id == ambiguous_id == pid


def test_identity_distinguishes_modifications_without_an_accession(tmp_path):
    """Two modifications of different mass but no UNIMOD accession are two proteoforms."""
    first = _td_id(sequence="PKRKAE", end=6, signature="+15.9949")
    second = _td_id(sequence="PKRKAE", end=6, signature="+42.0106")
    assert first != second
    for name, signature in (("first", "+15.9949"), ("second", "+42.0106")):
        with ProteoformCompositionWriter(tmp_path / f"{name}.proteoform_composition.parquet") as writer:
            writer.write_batch(
                [
                    make_td_record(
                        proteoform_composition_id=None,
                        sequence="PKRKAE",
                        protein_end=6,
                        modification_signature=signature,
                    )
                ]
            )
    ids = {
        pq.read_table(tmp_path / f"{name}.proteoform_composition.parquet").column("proteoform_composition_id")[0].as_py()
        for name in ("first", "second")
    }
    assert len(ids) == 2


def test_invalid_top_down_shape_fails_strict_validation(tmp_path):
    """A span that disagrees with the sequence, a modification position and a bad shift are reported."""
    import qpx

    with ProteoformCompositionWriter(tmp_path / "exp.proteoform_composition.parquet") as writer:
        writer.write_batch(
            [
                make_td_record(
                    proteoform_composition_id=None,
                    protein_end=99,
                    modifications=[{"name": "Dimethyl", "accession": "UNIMOD:36", "positions": [{"position": 999}]}],
                    mass_shifts=[_shift(0, 999)],
                )
            ]
        )
    ds = qpx.open_dataset(str(tmp_path))
    try:
        issues = ds.validate(["proteoform_composition"], strict=True)["proteoform_composition"].issues
    finally:
        ds.close()
    checks = {issue.check for issue in issues}
    assert {"invalid_protein_span", "modification_position_present", "invalid_mass_shift_range"} <= checks
    assert [issue.check for issue in issues].count("invalid_protein_span") == 1


def test_a_single_file_gets_the_top_down_shape_checks(tmp_path):
    """qpxc validate --file runs the same shape checks as a dataset validation."""
    from qpx.core.data import ProteoformComposition

    path = tmp_path / "exp.proteoform_composition.parquet"
    with ProteoformCompositionWriter(path) as writer:
        writer.write_batch([make_td_record(proteoform_composition_id=None, protein_end=99)])
    issues = ProteoformComposition.from_file(path).validate(strict=True).issues
    assert [(issue.check, issue.severity) for issue in issues if issue.check == "invalid_protein_span"] == [
        ("invalid_protein_span", "error")
    ]


def test_dangling_proteoform_link_is_reported(tmp_path):
    """A PrSM whose proteoform_composition_id names no proteoform_composition row fails strict validation."""
    import qpx

    td_id = _td_id()
    with ProteoformCompositionWriter(tmp_path / "exp.proteoform_composition.parquet") as writer:
        writer.write_batch([make_td_record(proteoform_composition_id=td_id)])
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch([_prsm(td_id + 1)])

    ds = qpx.open_dataset(str(tmp_path))
    try:
        issues = ds.validate(["prsm", "proteoform_composition"], strict=True)["prsm"].issues
    finally:
        ds.close()
    assert [issue.check for issue in issues] == ["dangling_proteoform_composition_id"]
    assert issues[0].severity == "error"


def test_filters(tmp_path):
    """The accessors filter by proteoform, protein, run and q-value."""
    import qpx

    td_id = _td_id()
    with ProteoformCompositionWriter(tmp_path / "exp.proteoform_composition.parquet") as writer:
        writer.write_batch(
            [
                make_td_record(proteoform_composition_id=td_id, proteoform_qvalue=0.001),
                make_td_record(
                    proteoform_composition_id=_td_id(sequence="MAAA", end=4),
                    sequence="MAAA",
                    protein_end=4,
                    proteoform_qvalue=0.5,
                ),
            ]
        )
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch([_prsm(td_id, qvalue=0.001), _prsm(td_id, scan=[43], qvalue=0.4)])

    ds = qpx.open_dataset(str(tmp_path))
    try:
        assert ds.proteoform_composition.by_protein("P02313").count() == 2
        assert ds.proteoform_composition.confident(0.01).count() == 1
        assert ds.proteoform_composition.by_run("run_01").count() == 2
        assert ds.prsm.by_proteoform_composition(td_id).count() == 2
        assert ds.prsm.by_protein("P02313").count() == 2
        assert ds.prsm.confident(0.01).count() == 1
    finally:
        ds.close()


def test_prsm_identity_separates_positional_isomers(tmp_path):
    """Two isomers of one composition on one spectrum keep distinct PrSM ids."""
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch(
            [
                _prsm(11, peptidoform="MPK[UNIMOD:1]RK", charge=3),
                _prsm(11, peptidoform="MPKRK[UNIMOD:1]", charge=3),
            ]
        )
    rows = pq.read_table(tmp_path / "exp.prsm.parquet", columns=["prsm_id", "proteoform_composition_id"]).to_pylist()
    assert len({row["prsm_id"] for row in rows}) == 2
    assert {row["proteoform_composition_id"] for row in rows} == {11}


def test_identity_includes_the_quantification_unit():
    """A run group and a label are identity, so the same composition in another unit is another row."""
    assert len({_td_id(), _td_id(grouped_runs=("run_02",)), _td_id(label="TMT126")}) == 3


def test_prsm_carries_the_review_fields(tmp_path):
    """The precursor-confidence, level, candidate, fragment and termini fields round-trip."""
    candidate = {
        "position": 3,
        "amino_acid": "K",
        "name": "Acetyl",
        "accession": "UNIMOD:1",
        "mass_delta": 42.0106,
        "probability": 0.85,
        "assigned": True,
        "alternative_group": 1,
        "scores": None,
    }
    shift = {"left_bp_pos": 3, "right_bp_pos": 5, "shift": 42.0106, "alterations": None, "fragment_count": 3}
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch(
            [
                _prsm(
                    None,
                    proteoform_level="2A",
                    precursor_mass=None,
                    precursor_mass_qscore=0.97,
                    precursor_snr=12.5,
                    proteoform_mass_source="complementary_fragment_pairs",
                    modification_candidates=[candidate],
                    mass_shifts=[shift],
                    charge_array=[1, 2],
                    ion_type_array=["b3", "y4"],
                    termini_determined=False,
                    protein_start=None,
                    protein_end=None,
                )
            ]
        )
    row = pq.read_table(tmp_path / "exp.prsm.parquet").to_pylist()[0]
    assert row["proteoform_level"] == "2A"
    assert row["precursor_mass"] is None
    assert row["precursor_mass_qscore"] == 0.97
    assert row["precursor_snr"] == 12.5
    assert row["proteoform_mass_source"] == "complementary_fragment_pairs"
    assert row["modification_candidates"][0]["alternative_group"] == 1
    assert row["mass_shifts"][0]["fragment_count"] == 3
    assert row["charge_array"] == [1, 2]
    assert row["ion_type_array"] == ["b3", "y4"]
    assert row["termini_determined"] is False
    assert row["proteoform_composition_id"] is None


def test_undetermined_termini_must_not_link(tmp_path):
    """A row that leaves a terminus undetermined cannot name a composition."""
    import qpx

    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch([_prsm(11, termini_determined=False, protein_start=None, protein_end=None, mass_shifts=None)])
    ds = qpx.open_dataset(str(tmp_path))
    try:
        issues = ds.validate(["prsm"], strict=True)["prsm"].issues
    finally:
        ds.close()
    assert "undetermined_termini_linked" in {issue.check for issue in issues}


def test_prsm_must_link_to_the_row_of_its_unit(tmp_path):
    """A composition of another run does not resolve the link, even when the id exists."""
    import qpx

    td_id = _td_id(grouped_runs=("run_02",))
    with ProteoformCompositionWriter(tmp_path / "exp.proteoform_composition.parquet") as writer:
        writer.write_batch([make_td_record(proteoform_composition_id=td_id, grouped_runs=["run_02"])])
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch([_prsm(td_id)])

    ds = qpx.open_dataset(str(tmp_path))
    try:
        issues = ds.validate(["prsm", "proteoform_composition"], strict=True)["prsm"].issues
    finally:
        ds.close()
    assert "dangling_proteoform_composition_id" in {issue.check for issue in issues}
