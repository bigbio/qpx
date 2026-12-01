"""Top-down (prsm and td_proteoform) view tests."""

import pyarrow.parquet as pq

from qpx.core.data import PrsmSchema, TdProteoformSchema
from qpx.core.data.identity import derive_composite_id
from qpx.writers import PrsmWriter, TdProteoformWriter


def _td_id(protein="P02313", sequence="MPKRK", start=1, end=5, signature=""):
    """The proteoform id a writer derives for a composition, as the schema declares it."""
    return derive_composite_id(
        {
            "protein_accession": protein,
            "sequence": sequence,
            "protein_start": start,
            "protein_end": end,
            "modification_signature": signature,
        },
        TdProteoformSchema.identity_composite,
    )


def make_td_record(**overrides):
    """A valid td_proteoform row."""
    values = {
        "proteoform_id": _td_id(),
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


def _prsm(proteoform_id, **overrides):
    """A valid prsm row for *proteoform_id*."""
    values = {
        "proteoform_id": proteoform_id,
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
        "proteoform_id",
        "precursor_mass",
        "n_terminal_form",
        "mass_shifts",
        "protein_start",
        "modification_signature",
    ):
        assert name in prsm
    assert "psm_id" not in prsm

    td = {field.name for field in TdProteoformSchema.get_arrow_schema()}
    for name in (
        "proteoform_id",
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
    with TdProteoformWriter(tmp_path / "exp.td_proteoform.parquet") as writer:
        writer.write_batch([make_td_record(proteoform_id=td_id)])
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch([_prsm(td_id)])

    table = pq.read_table(tmp_path / "exp.td_proteoform.parquet")
    assert table.column("proteoform_id").to_pylist() == [td_id]
    prsm = pq.read_table(tmp_path / "exp.prsm.parquet")
    assert prsm.column("proteoform_id").to_pylist() == [td_id]
    assert prsm.column("prsm_id").null_count == 0

    ds = qpx.open_dataset(str(tmp_path))
    try:
        assert ds.validate(["prsm", "td_proteoform"], strict=True)["prsm"].is_valid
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


def test_proteoform_identity_ignores_localisation_ranges(tmp_path):
    """Two spectra that localise one modification differently are one proteoform, and one id."""
    modification = {"name": "Dimethyl", "accession": "UNIMOD:36", "positions": []}
    pid = _td_id(sequence="AKPEP", end=5, signature="UNIMOD:36")
    localised = make_td_record(
        proteoform_id=pid,
        sequence="AKPEP",
        peptidoform="AK[UNIMOD:36]PEP",
        protein_end=5,
        modification_signature="UNIMOD:36",
        modifications=[modification],
        mass_shifts=[_shift(2, 2)],
    )
    ambiguous = make_td_record(
        proteoform_id=pid,
        sequence="AKPEP",
        peptidoform="AKP[UNIMOD:36]EP",
        protein_end=5,
        modification_signature="UNIMOD:36",
        modifications=[modification],
        mass_shifts=[_shift(2, 3)],
    )
    for name, record in (("localised", localised), ("ambiguous", ambiguous)):
        with TdProteoformWriter(tmp_path / f"{name}.td_proteoform.parquet") as writer:
            writer.write_batch([record])
    localised_id = pq.read_table(tmp_path / "localised.td_proteoform.parquet").column("proteoform_id")[0].as_py()
    ambiguous_id = pq.read_table(tmp_path / "ambiguous.td_proteoform.parquet").column("proteoform_id")[0].as_py()
    assert localised_id == ambiguous_id == pid


def test_identity_distinguishes_modifications_without_an_accession(tmp_path):
    """Two modifications of different mass but no UNIMOD accession are two proteoforms."""
    first = _td_id(sequence="PKRKAE", end=6, signature="+15.9949")
    second = _td_id(sequence="PKRKAE", end=6, signature="+42.0106")
    assert first != second
    for name, signature in (("first", "+15.9949"), ("second", "+42.0106")):
        with TdProteoformWriter(tmp_path / f"{name}.td_proteoform.parquet") as writer:
            writer.write_batch(
                [
                    make_td_record(
                        proteoform_id=None,
                        sequence="PKRKAE",
                        protein_end=6,
                        modification_signature=signature,
                    )
                ]
            )
    ids = {
        pq.read_table(tmp_path / f"{name}.td_proteoform.parquet").column("proteoform_id")[0].as_py()
        for name in ("first", "second")
    }
    assert len(ids) == 2


def test_invalid_top_down_shape_fails_strict_validation(tmp_path):
    """A span that disagrees with the sequence, a modification position and a bad shift are reported."""
    import qpx

    with TdProteoformWriter(tmp_path / "exp.td_proteoform.parquet") as writer:
        writer.write_batch(
            [
                make_td_record(
                    proteoform_id=None,
                    protein_end=99,
                    modifications=[{"name": "Dimethyl", "accession": "UNIMOD:36", "positions": [{"position": 999}]}],
                    mass_shifts=[_shift(0, 999)],
                )
            ]
        )
    ds = qpx.open_dataset(str(tmp_path))
    try:
        issues = ds.validate(["td_proteoform"], strict=True)["td_proteoform"].issues
    finally:
        ds.close()
    checks = {issue.check for issue in issues}
    assert {"invalid_protein_span", "modification_position_present", "invalid_mass_shift_range"} <= checks
    assert [issue.check for issue in issues].count("invalid_protein_span") == 1


def test_a_single_file_gets_the_top_down_shape_checks(tmp_path):
    """qpxc validate --file runs the same shape checks as a dataset validation."""
    from qpx.core.data import TdProteoform

    path = tmp_path / "exp.td_proteoform.parquet"
    with TdProteoformWriter(path) as writer:
        writer.write_batch([make_td_record(proteoform_id=None, protein_end=99)])
    issues = TdProteoform.from_file(path).validate(strict=True).issues
    assert [(issue.check, issue.severity) for issue in issues if issue.check == "invalid_protein_span"] == [
        ("invalid_protein_span", "error")
    ]


def test_dangling_proteoform_link_is_reported(tmp_path):
    """A PrSM whose proteoform_id names no td_proteoform row fails strict validation."""
    import qpx

    td_id = _td_id()
    with TdProteoformWriter(tmp_path / "exp.td_proteoform.parquet") as writer:
        writer.write_batch([make_td_record(proteoform_id=td_id)])
    with PrsmWriter(tmp_path / "exp.prsm.parquet") as writer:
        writer.write_batch([_prsm(td_id + 1)])

    ds = qpx.open_dataset(str(tmp_path))
    try:
        issues = ds.validate(["prsm", "td_proteoform"], strict=True)["prsm"].issues
    finally:
        ds.close()
    assert [issue.check for issue in issues] == ["dangling_proteoform_id"]
    assert issues[0].severity == "error"


def test_filters(tmp_path):
    """The accessors filter by proteoform, protein, run and q-value."""
    import qpx

    td_id = _td_id()
    with TdProteoformWriter(tmp_path / "exp.td_proteoform.parquet") as writer:
        writer.write_batch(
            [
                make_td_record(proteoform_id=td_id, proteoform_qvalue=0.001),
                make_td_record(
                    proteoform_id=_td_id(sequence="MAAA", end=4),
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
        assert ds.td_proteoform.by_protein("P02313").count() == 2
        assert ds.td_proteoform.confident(0.01).count() == 1
        assert ds.td_proteoform.by_run("run_01").count() == 2
        assert ds.prsm.by_proteoform(td_id).count() == 2
        assert ds.prsm.by_protein("P02313").count() == 2
        assert ds.prsm.confident(0.01).count() == 1
    finally:
        ds.close()
