"""andes converter tests: the bundle ``andes --output-parquet`` writes, to QPX views."""

from __future__ import annotations

import logging
import os
import shutil
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

import qpx
from qpx.cli.main import qpx_main
from qpx.converters.andes import AndesConverter
from qpx.converters.andes.psm_records import _ipf_sites, missed_cleavages, psm_row
from qpx.transforms.migrate import migrate_dataset

# Ten psms.parquet rows of andes 0.4.0 (--rescore --localize ipf) on two PDC000734 TMTpro runs,
# with the six features naming them and the pg rows of their proteins: rows 3 and 5-9 are
# quantified, 5, 8 and 9 carry an IPF label without modification names and 6 and 7 one with
# them, 8 has TMTpro on its N-terminus and its lysine, 4 is a target andes ranked second passing
# 1 % FDR, 1 an unquantified target, 0 and 2 decoys.
ANDES = Path(__file__).resolve().parent.parent / "examples" / "andes"
F01 = "01CPTAC_SKCM_Retro_P_PNNL_02042025_f01"
F03 = "01CPTAC_SKCM_Retro_P_PNNL_02042025_f03"


@pytest.fixture(scope="module")
def converted(tmp_path_factory):
    out = tmp_path_factory.mktemp("andes")
    AndesConverter().convert(ANDES, out)
    return out


def _psms(out: Path) -> list[dict]:
    return pq.read_table(out / "andes.psm.parquet").to_pylist()


def _score(row: dict, name: str) -> float:
    return next(score["score_value"] for score in row["additional_scores"] if score["score_name"] == name)


def _bundle(tmp_path: Path, replaced: dict[str, pa.Table | None]) -> Path:
    """The fixture bundle with the files in *replaced* holding another table, or left out for None."""
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    for path in ANDES.glob("*.parquet"):
        if path.name not in replaced:
            shutil.copy(path, bundle / path.name)
        elif replaced[path.name] is not None:
            pq.write_table(replaced[path.name], bundle / path.name)
    return bundle


def _record(row: int) -> dict:
    return pq.read_table(ANDES / "psms.parquet").slice(row, 1).to_pylist()[0]


def _candidates(row: dict) -> list[tuple]:
    return [
        (c["position"], c["name"], round(c["probability"], 3), c["assigned"], c["alternative_group"])
        for c in row["modification_candidates"]
    ]


def test_the_conversion_passes_conformance(converted):
    """The converted views pass every check of ``qpxc validate --conformance``."""
    with qpx.open_dataset(str(converted)) as ds:
        results = ds.validate(strict=True, semantic=True, check_identity=True)
    assert {
        (view, issue.check) for view, result in results.items() for issue in result.issues if issue.severity != "info"
    } == set()


def test_each_psm_links_the_feature_naming_its_row(converted):
    """psm.feature_id takes the feature whose psm_ids hold the row number, which has the same identity."""
    features = {row["feature_id"]: row for row in pq.read_table(converted / "andes.feature.parquet").to_pylist()}
    linked = {index: row for index, row in enumerate(_psms(converted)) if row["feature_id"] is not None}
    assert sorted(linked) == [3, 5, 6, 7, 8, 9]
    assert {row["feature_id"] for row in linked.values()} == set(features)
    for row in linked.values():
        feature = features[row["feature_id"]]
        assert [row[field] for field in ("run_file_name", "scan", "peptidoform", "charge")] == [
            feature[field] for field in ("run_file_name", "scan", "peptidoform", "charge")
        ]


def test_runs_are_the_spectrum_files(converted):
    """The run is the spectrum file of the hit, not the run_identifier andes gives the whole search."""
    assert [row["run_file_name"] for row in _psms(converted)] == [F01] * 9 + [F03]


def test_rank_is_the_position_among_the_hits_of_the_spectrum(converted):
    """hit_index + 1 is the rank score: the hit Percolator keeps for a spectrum need not be andes' first."""
    psms = _psms(converted)
    assert [_score(row, "rank") for row in psms] == [3.0, 1.0, 1.0, 1.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0]
    assert psms[4]["qvalue"] < 0.01


def test_an_unnamed_ipf_label_gives_the_candidates_of_its_modification(converted):
    """``2:0.049;3:0.951`` on LSS[Phospho]VPR: the placed site keeps the full probability andes gives it."""
    row = _psms(converted)[5]
    assert _candidates(row) == [(2, "Phospho", 0.049, False, 1), (3, "Phospho", 0.951, True, 1)]
    (phospho,) = [mod for mod in row["modifications"] if mod["name"] == "Phospho"]
    assert phospho["positions"][0]["scores"][0]["score_value"] == pytest.approx(0.9509531555881298)


def test_a_named_ipf_label_gives_each_modification_its_sites(converted):
    """``2[Phospho]:0.234;4[Phospho]:0.766;5[Oxidation]:1.000``: andes placed the phosphate on the less likely site."""
    row = _psms(converted)[7]
    assert row["peptidoform"] == "[UNIMOD:2016]-FS[UNIMOD:21]PTM[UNIMOD:35]GR"
    assert _candidates(row) == [
        (2, "Phospho", 0.234, True, 1),
        (4, "Phospho", 0.766, False, 1),
        (5, "Oxidation", 1.0, True, 2),
    ]


def test_a_modification_on_two_sites_is_one_entry(converted):
    """andes writes one entry per site; QPX one per modification, with both positions."""
    row = _psms(converted)[8]
    assert row["peptidoform"] == "[UNIMOD:2016]-LASS[UNIMOD:21]PK[UNIMOD:2016]"
    assert [(mod["name"], [p["position"] for p in mod["positions"]]) for mod in row["modifications"]] == [
        ("TMTpro", [0, 6]),
        ("Phospho", [4]),
    ]
    assert _candidates(row) == [(3, "Phospho", 0.049, False, 1), (4, "Phospho", 0.951, True, 1)]


def test_hits_without_an_ipf_label_have_no_candidates(converted):
    assert [row["modification_candidates"] for row in _psms(converted)[:5]] == [None] * 5


def test_ipf_sites_of_a_mass_the_user_named_follow_its_unimod_entry():
    """andes names a modification the user gave by mass without an accession; the peptidoform gives it Phospho."""
    record = _record(5)
    record["peptidoform"] = record["peptidoform"].replace("UNIMOD:21", "+79.96633")
    for mod in record["modifications"]:
        if mod["accession"] == "UNIMOD:21":
            mod.update(name="CustomPhospho", accession=None)
    assert _candidates(psm_row(record, None, "Trypsin")) == [(2, "Phospho", 0.049, False, 1), (3, "Phospho", 0.951, True, 1)]


def test_a_native_id_keeps_all_its_numbers_in_the_scan():
    """andes keeps the ``scan=`` number of a native id; two frames of one scan number are two spectra."""
    record = _record(3)
    record["spectrum_reference"] = "frame=120 scan=475"
    assert psm_row(record, None, "Trypsin")["scan"] == [120, 475]
    record["spectrum_reference"] = "run01.1234.1234.2"
    assert psm_row(record, None, "Trypsin")["scan"] == [record["scan"]]


@pytest.mark.parametrize(
    ("references", "source"),
    [(None, "spectrum_reference"), (["title=spectrum"] * 10, "scan"), (["title=spectrum"] * 9 + ["scan=1"], None)],
    ids=["native ids", "mgf titles", "both"],
)
def test_ontology_names_the_column_the_scans_come_from(tmp_path, references, source):
    """A native id gives the scan, an MGF title andes' scan number; a mix of both has no one source column."""
    psms = pq.read_table(ANDES / "psms.parquet")
    if references is not None:
        index = psms.schema.get_field_index("spectrum_reference")
        psms = psms.set_column(index, "spectrum_reference", pa.array(references, pa.string()))
    out = AndesConverter().convert(_bundle(tmp_path, {"psms.parquet": psms}), tmp_path / "out")
    ontology = pq.read_table(out / "andes.ontology.parquet").to_pylist()
    assert [row["source_column_name"] for row in ontology if (row["view"], row["field_name"]) == ("psm", "scan")] == [source]


def test_a_protein_matched_at_several_places_is_one_accession():
    record = _record(3)
    record["protein_accessions"] = [{**protein, "start": start} for protein in record["protein_accessions"] for start in (1, 9)]
    accessions = psm_row(record, None, "Trypsin")["protein_accessions"]
    assert accessions and len(accessions) == len(set(accessions))


@pytest.mark.parametrize(
    ("sequence", "enzyme", "expected"),
    [
        ("RPSVFER", "Trypsin", 1),
        ("ADEK", "GluC", 1),
        ("FPLK", "Chymotrypsin", 2),
        ("ADDK", "AspN", 2),
        ("PEPTIDEK", "NoCleavage", 0),
        ("PEPTIDEK", "NonSpecific", None),
        ("PEPTIDEK", None, None),
    ],
)
def test_missed_cleavages_follow_the_rules_of_andes(sequence, enzyme, expected):
    """andes cleaves before proline and Glu-C after E only, unlike the rules of other engines."""
    assert missed_cleavages(sequence, enzyme) == expected


def test_the_reporter_scan_level_and_purity_take_their_fields(converted):
    """andes writes them as cv_params and a score; the isolation purity is the parent ion fraction."""
    features = pq.read_table(converted / "andes.feature.parquet").to_pylist()
    assert [row["quant_scan"] for row in features] == [row["scan"] for row in features]
    assert {row["quant_ms_level"] for row in features} == {2}
    assert features[0]["parent_ion_fraction"] == pytest.approx(0.9783, abs=1e-4)
    assert features[0]["cv_params"] == [{"cv_name": "andes_group_unique", "cv_value": "false"}]
    assert "precursor_purity" not in {s["score_name"] for row in features for s in row["additional_scores"]}


def test_the_interference_of_andes_is_the_reporter_interference(converted):
    """andes' share of the reporter signal from co-isolated peptides keeps its value and direction under the QPX name."""

    def scores(rows, name):
        return sorted(
            (s["score_value"], s["higher_better"])
            for row in rows
            for s in row["additional_scores"] or []
            if s["score_name"] == name
        )

    written = pq.read_table(converted / "andes.feature.parquet").to_pylist()
    source = pq.read_table(ANDES / "quantms.feature.parquet").to_pylist()
    assert len(scores(written, "reporter_interference")) == 6
    assert scores(written, "reporter_interference") == scores(source, "interference")
    assert not scores(written, "interference")
    ontology = pq.read_table(converted / "andes.ontology.parquet").to_pylist()
    assert ("reporter_interference", "feature") in {(row["field_name"], row["view"]) for row in ontology}


def test_a_feature_transferred_from_another_run_names_no_psm(tmp_path):
    """With --mbr andes clears the psm_ids of a transferred feature and says how it found each one."""
    table = pq.read_table(ANDES / "quantms.feature.parquet")
    rest = table.num_rows - 1
    for name in ("psm_ids", "id_run_file_name"):
        column = table.column(name)
        table = table.set_column(
            table.schema.get_field_index(name), name, pa.concat_arrays([pa.nulls(1, column.type), column.chunk(0)[1:]])
        )
    table = table.append_column("evidence_type", pa.array(["transfer_ms2"] + ["identified"] * rest))
    table = table.append_column("transfer_q", pa.array([0.002] + [None] * rest, pa.float64()))
    table = table.append_column("quant_q", pa.array([0.003] + [None] * rest, pa.float64()))
    table = table.append_column("quantity_se", pa.array([1e4] + [None] * rest, pa.float64()))
    table = table.append_column("claimed_by", pa.array(["PEPTIDEK/2"] + [None] * rest))
    table = table.append_column("claim_co_apex", pa.array([False] + [None] * rest))
    out = AndesConverter().convert(_bundle(tmp_path, {"quantms.feature.parquet": table}), tmp_path / "out")
    features = pq.read_table(out / "andes.feature.parquet").to_pylist()
    assert [row["identification_type"] for row in features] == ["transferred"] + ["direct"] * rest
    assert [row["match_qvalue"] for row in features] == [pytest.approx(0.002)] + [None] * rest
    scores = [{s["score_name"]: s["score_value"] for s in row["additional_scores"]} for row in features]
    assert [(score.get("quant_q"), score.get("quantity_se")) for score in scores] == [(0.003, 1e4)] + [(None, None)] * rest
    assert features[0]["cv_params"] == [
        {"cv_name": "claimed_by", "cv_value": "PEPTIDEK/2"},
        {"cv_name": "claim_co_apex", "cv_value": "false"},
        {"cv_name": "andes_group_unique", "cv_value": "false"},
    ]
    assert [index for index, row in enumerate(_psms(out)) if row["feature_id"] is not None] == [5, 6, 7, 8, 9]


def test_a_quantification_that_kept_no_row_writes_no_feature_view(tmp_path):
    """andes writes the feature file of a quantification that kept no row."""
    empty = pq.read_table(ANDES / "quantms.feature.parquet").slice(0, 0)
    out = AndesConverter().convert(_bundle(tmp_path, {"quantms.feature.parquet": empty}), tmp_path / "out")
    assert not (out / "andes.feature.parquet").exists()
    assert {row["feature_id"] for row in _psms(out)} == {None}
    steps = pq.read_table(out / "andes.provenance.parquet").to_pylist()
    assert [(step["step_name"], step["output_views"]) for step in steps] == [
        ("andes database search and quantification", ["pg", "psm"]),
        ("andes_to_qpx", ["pg", "psm", "ontology"]),
    ]


def test_predicted_rt_is_in_seconds(converted):
    minutes = pq.read_table(ANDES / "psms.parquet", columns=["predicted_rt"]).column(0).to_pylist()
    assert [row["predicted_rt"] for row in _psms(converted)] == pytest.approx([60 * m for m in minutes], rel=1e-6)


def test_decoy_accessions_keep_their_marker(converted):
    psms = _psms(converted)
    assert psms[0]["is_decoy"]
    assert psms[0]["protein_accessions"] == ["XXX_Q9H4I9", "XXX_Q6X4W1"]


def test_scores_take_snake_case_names(converted):
    assert {"q_value", "rawscore", "andes_rawscore", "rank"} <= {
        s["score_name"] for s in _psms(converted)[3]["additional_scores"]
    }
    pg = pq.read_table(converted / "andes.pg.parquet").to_pylist()
    assert "andes_best_peptide_score" in {s["score_name"] for row in pg for s in row["additional_scores"] or []}


def test_a_bundle_without_quantification_replaces_the_views_of_an_earlier_conversion(tmp_path):
    """Converted into the folder of a quantified conversion, it leaves no feature or pg view of it."""
    out = AndesConverter().convert(ANDES, tmp_path / "out")
    AndesConverter().convert(_bundle(tmp_path, {"quantms.feature.parquet": None, "quantms.pg.parquet": None}), out)
    assert sorted(path.name for path in out.glob("*.parquet")) == [
        "andes.dataset.parquet",
        "andes.ontology.parquet",
        "andes.provenance.parquet",
        "andes.psm.parquet",
    ]
    assert {row["feature_id"] for row in _psms(out)} == {None}


def test_the_converted_unique_has_the_current_definition(converted):
    """The converter sets unique itself, so the version of andes' own file does not define it."""
    assert pq.read_metadata(ANDES / "quantms.feature.parquet").metadata[b"qpx_version"] == b"1.1"
    assert b"qpx.unique_definition" not in pq.read_metadata(converted / "andes.feature.parquet").metadata


def test_a_pg_file_of_andes_in_the_output_folder_stops_the_conversion_before_any_view_is_written(tmp_path):
    """andes' pg file may be a link to the file the pg view would replace; the feature view is not written first."""
    bundle = _bundle(tmp_path, {})
    output = tmp_path / "out"
    output.mkdir()
    (bundle / "quantms.pg.parquet").rename(output / "quantms.pg.parquet")
    (bundle / "quantms.pg.parquet").symlink_to(output / "quantms.pg.parquet")
    (output / "quantms.feature.parquet").write_bytes(b"earlier")
    with pytest.raises(ValueError, match="The pg view would replace andes'"):
        AndesConverter().convert(bundle, output, output_prefix="quantms")
    assert (output / "quantms.feature.parquet").read_bytes() == b"earlier"


def _link_files(folder: Path, target: Path) -> Path:
    """*folder* holding a relative link to each file of *target*, as a workflow stages its inputs."""
    folder.mkdir()
    for path in target.iterdir():
        (folder / path.name).symlink_to(os.path.relpath(path, folder))
    return folder


@pytest.mark.parametrize("staged", ["folder", "link to the folder", "links to the files", "links to links"])
def test_a_conversion_into_the_andes_folder_does_not_replace_its_files(tmp_path, staged):
    """With the prefix andes names its files by, the feature view would replace andes' feature file, or a link that
    andes' file is reached through, as a workflow stages it."""
    bundle = _bundle(tmp_path, {})
    andes_dir = output = bundle
    if staged == "link to the folder":
        output = tmp_path / "link"
        output.symlink_to(bundle)
    elif staged == "links to the files":
        andes_dir = output = _link_files(tmp_path / "staged", bundle)
    elif staged == "links to links":
        output = _link_files(tmp_path / "middle", bundle)
        andes_dir = _link_files(tmp_path / "staged", output)
    before = (bundle / "quantms.feature.parquet").read_bytes()
    result = CliRunner().invoke(
        qpx_main,
        ["convert", "andes", "--andes-dir", str(andes_dir), "--output-folder", str(output), "--output-prefix", "quantms"],
    )
    assert result.exit_code == 1
    assert "would replace quantms.feature.parquet, quantms.pg.parquet, which it reads" in result.output
    with pytest.raises(ValueError, match="would replace andes'"):
        AndesConverter().convert(andes_dir, output, output_prefix="quantms")
    assert (andes_dir / "quantms.feature.parquet").read_bytes() == before


def test_cli_converts(tmp_path):
    out = tmp_path / "out"
    result = CliRunner().invoke(
        qpx_main, ["convert", "andes", "--andes-dir", str(ANDES), "--output-folder", str(out), "--no-mudata"]
    )
    assert result.exit_code == 0, result.output
    names = {path.name for path in out.iterdir()}
    assert {"andes.psm.parquet", "andes.feature.parquet", "andes.pg.parquet", "andes.dataset.parquet"} <= names


@pytest.mark.parametrize(
    ("extra_accession", "psm_decoy", "expected"),
    [
        pytest.param("P49448", False, (False, True), id="protein-outside-reported-groups"),
        pytest.param("XXX_sp|P49448|DHE4_HUMAN", False, (True, True), id="decoy-accession"),
        pytest.param("sp|CONTAM_P00367|CONTAM_DHE3_HUMAN", False, (False, True), id="contaminant-copy"),
        pytest.param("O00541", False, (False, False), id="protein-in-another-reported-group"),
        pytest.param("P49448", True, (None, None), id="no-target-psm"),
    ],
)
def test_specificity_of_a_transferred_feature_uses_target_psms_and_reported_groups(
    tmp_path, extra_accession, psm_decoy, expected
):
    """A transferred feature uses PSMs of its I/L-folded sequence, including hits it does not link to."""
    source = pq.read_table(ANDES / "quantms.feature.parquet").slice(0, 1)
    feature = {**source.to_pylist()[0], "psm_ids": None, "id_run_file_name": None}
    feature_table = pa.Table.from_pylist([feature], schema=source.schema).append_column(
        "evidence_type", pa.array(["transfer_ms2"])
    )
    source = pq.read_table(ANDES / "psms.parquet").slice(3, 1)
    psm = source.to_pylist()[0]
    protein = psm["protein_accessions"][0]
    psm.update(sequence="LSATGR", peptidoform="[UNIMOD:2016]-LSATGR", is_decoy=psm_decoy)
    second = {**psm, "protein_accessions": [{**protein, "accession": extra_accession}], "scan": psm["scan"] + 1}
    second["spectrum_reference"] = psm["spectrum_reference"].rsplit("=", 1)[0] + f"={second['scan']}"
    psm["protein_accessions"] = [protein, {**protein, "accession": "P00367"}]
    psms = pa.Table.from_pylist([psm, second], schema=source.schema)
    out = AndesConverter().convert(
        _bundle(tmp_path, {"quantms.feature.parquet": feature_table, "psms.parquet": psms}), tmp_path / "out"
    )
    (row,) = pq.read_table(out / "andes.feature.parquet").to_pylist()
    assert (row["unique"], row["is_group_unique"]) == expected
    assert row["cv_params"] == [{"cv_name": "andes_group_unique", "cv_value": "false"}]
    assert {row["feature_id"] for row in _psms(out)} == {None}


def test_specificity_without_a_group_keeps_andes_protein_uniqueness(tmp_path):
    source = pq.read_table(ANDES / "quantms.feature.parquet").slice(1, 1)
    table = pa.Table.from_pylist([{**source.to_pylist()[0], "pg_global_qvalue": None}], schema=source.schema)
    out = AndesConverter().convert(_bundle(tmp_path, {"quantms.feature.parquet": table}), tmp_path / "out")
    (row,) = pq.read_table(out / "andes.feature.parquet").to_pylist()
    assert (row["unique"], row["is_group_unique"], row["cv_params"]) == (True, None, None)


def test_migrating_a_converted_dataset_keeps_its_features(tmp_path):
    """The andes fixes apply to andes' own files: QPX output migrated again keeps is_group_unique and the transfer fields."""
    table = pq.read_table(ANDES / "quantms.feature.parquet")
    groups = table.column("pg_accessions").to_pylist()
    groups[1] = groups[1] + groups[0]
    table = table.set_column(
        table.schema.get_field_index("pg_accessions"), "pg_accessions", pa.array(groups, table.schema.field("pg_accessions").type)
    )
    table = table.append_column(
        "evidence_type", pa.array(["identified", "transfer_ms1", "identified", "identified", "transfer_ms2", "identified"])
    )
    table = table.append_column("transfer_q", pa.array([None, 0.004, None, None, 0.012, None], pa.float64()))
    out = AndesConverter().convert(_bundle(tmp_path, {"quantms.feature.parquet": table}), tmp_path / "out")
    migrate_dataset(out, tmp_path / "again")
    columns = ["feature_id", "unique", "is_group_unique", "identification_type", "match_qvalue", "cv_params"]
    once = pq.read_table(out / "andes.feature.parquet", columns=columns).sort_by("feature_id").to_pylist()
    twice = pq.read_table(tmp_path / "again" / "andes.feature.parquet", columns=columns).sort_by("feature_id").to_pylist()
    assert twice == once
    assert sorted(row["match_qvalue"] for row in once if row["match_qvalue"] is not None) == pytest.approx([0.004, 0.012])


def test_migrate_warns_that_the_feature_psm_ids_are_dropped(tmp_path, caplog):
    """Without a psm view, migrate cannot keep the PSMs that andes features name by row number."""
    with caplog.at_level(logging.WARNING, logger="qpx.transforms.migrate"):
        migrate_dataset(ANDES, tmp_path / "migrated")
    assert "6 features of quantms.feature.parquet name their PSMs in psm_ids" in caplog.text
    features = pq.read_table(tmp_path / "migrated" / "quantms.feature.parquet").to_pylist()
    assert {(row["unique"], row["is_group_unique"]) for row in features} == {(None, None)}
    assert [row["cv_params"] for row in features] == [
        [{"cv_name": "andes_group_unique", "cv_value": value}] for value in ("false", "true", "true", "true", "true", "false")
    ]


@pytest.mark.parametrize("command", [None, "gene-map"])
def test_migrate_gives_andes_rows_one_modification_entry_and_snake_case_scores(tmp_path, command):
    """andes writes one modification entry per site and pg scores such as ``andes:best_peptide_score``.

    A command that rewrites its files keeps their ``software_provider``, by which migrate knows such rows.
    """
    source = ANDES
    if command:
        source = tmp_path / "rewritten"
        fasta = tmp_path / "proteins.fasta"
        fasta.write_text(">sp|P12345|TEST_HUMAN Test GN=GENE1\nMPEPTIDEK\n")
        arguments = ["transform", command, "--dataset", str(ANDES), "--fasta", str(fasta), "--output-folder", str(source)]
        CliRunner().invoke(qpx_main, arguments, catch_exceptions=False)
    migrate_dataset(source, tmp_path / "migrated")
    features = pq.read_table(tmp_path / "migrated" / "quantms.feature.parquet").to_pylist()
    (feature,) = [row for row in features if row["peptidoform"] == "[UNIMOD:2016]-LASS[UNIMOD:21]PK[UNIMOD:2016]"]
    assert [(mod["name"], [p["position"] for p in mod["positions"]]) for mod in feature["modifications"]] == [
        ("TMTpro", [0, 6]),
        ("Phospho", [4]),
    ]
    for row in features:
        names = [mod["name"] for mod in row["modifications"]]
        assert len(names) == len(set(names))
    pg = pq.read_table(tmp_path / "migrated" / "quantms.pg.parquet").to_pylist()
    assert {s["score_name"] for row in pg for s in row["additional_scores"] or []} == {"andes_best_peptide_score"}


def _mod(name: str, accession: str, *sites: tuple[int, float]) -> dict:
    """An andes modification entry; a site without a probability has no IPF score."""
    positions = [
        {
            "position": position,
            "amino_acid": "S",
            "scores": None
            if value is None
            else [{"score_name": "ipf_site_probability", "score_value": value, "higher_better": True}],
        }
        for position, value in sites
    ]
    return {"name": name, "accession": accession, "positions": positions}


@pytest.mark.parametrize(
    ("label", "modifications", "expected"),
    [
        pytest.param(
            "3:0.985;4:0.015",
            [_mod("TMTpro", "UNIMOD:2016", (0, None)), _mod("Phospho", "UNIMOD:21", (3, 0.98512))],
            {"UNIMOD:21": {3: 0.98512, 4: 0.015}},
            id="unnamed-label-takes-the-placed-precision",
        ),
        pytest.param(
            "2:0.900;3:0.100;5:0.800",
            [_mod("Phospho", "UNIMOD:21", (2, 0.9)), _mod("Phospho", "UNIMOD:21", (5, 0.8))],
            {"UNIMOD:21": {2: 0.9, 3: 0.1, 5: 0.8}},
            id="one-entry-per-placed-site",
        ),
        pytest.param(
            "2[Phospho]:0.998;5[Oxidation]:1.000",
            [_mod("Phospho", "UNIMOD:21", (2, 0.9981)), _mod("Oxidation", "UNIMOD:35", (5, 1.0000000000000002))],
            {"UNIMOD:21": {2: 0.9981}, "UNIMOD:35": {5: 1.0}},
            id="named-label-and-sum-past-one",
        ),
    ],
)
def test_ipf_sites(label, modifications, expected):
    assert _ipf_sites(label, modifications) == expected
