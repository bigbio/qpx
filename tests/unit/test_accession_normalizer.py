"""Accession normalization rewrites accession values and nothing else."""

from __future__ import annotations

import base64
import contextlib

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from qpx.transforms.accession_normalizer import normalize_dataset_accessions, normalize_parquet, to_bare

_MEMBER = pa.struct([pa.field("accession", pa.string(), nullable=False), pa.field("start", pa.int32())])


def test_forward_maps_anchor_and_members_of_both_layouts(tmp_path):
    """Anchors and pg_accessions members are mapped; nulls, blanks and other columns are kept."""
    feature = tmp_path / "x.feature.parquet"
    pq.write_table(
        pa.table(
            {
                "anchor_protein": ["sp|P04114|A_HUMAN", None, "", "CONTAM_sp|CONTAM_P02768|CONTAM_ALBU_HUMAN"],
                "pg_accessions": pa.array(
                    [[{"accession": "sp|P04114|A_HUMAN", "start": 3}, None], None, [], [{"accession": "P01308", "start": None}]],
                    pa.list_(_MEMBER),
                ),
                "charge": [2, 3, 2, 1],
            }
        ),
        feature,
    )
    pg = tmp_path / "x.pg.parquet"
    pq.write_table(pa.table({"pg_accessions": [["tr|Q15149|PLEC_HUMAN", None, "P01308"], None]}), pg)

    result = normalize_parquet(feature, tmp_path / "out.feature.parquet")
    normalize_parquet(pg, tmp_path / "out.pg.parquet")

    table = pq.read_table(tmp_path / "out.feature.parquet")
    assert result["accessions_changed"] == 2
    assert table.column("anchor_protein").to_pylist() == ["P04114", None, "", "CONTAM_P02768"]
    assert table.column("pg_accessions").to_pylist() == [
        [{"accession": "P04114", "start": 3}, None],
        None,
        [],
        [{"accession": "P01308", "start": None}],
    ]
    assert table.column("charge").to_pylist() == [2, 3, 2, 1]
    assert pq.read_table(tmp_path / "out.pg.parquet").column("pg_accessions").to_pylist() == [["Q15149", None, "P01308"], None]


def test_file_without_changes_is_copied(tmp_path):
    """A view with nothing to normalize is copied byte for byte."""
    source = tmp_path / "x.pg.parquet"
    pq.write_table(pa.table({"anchor_protein": ["P04114"], "pg_accessions": [["P04114", "P02768"]]}), source)

    result = normalize_parquet(source, tmp_path / "out.pg.parquet")

    assert result["accessions_changed"] == 0
    assert (tmp_path / "out.pg.parquet").read_bytes() == source.read_bytes()


def test_psm_and_pepmap_accessions_are_normalized_and_a_pg_file_keeps_its_ids(tmp_path):
    """PSM-to-pg matching needs one spelling everywhere; a pg_id stays but no longer re-derives."""
    from qpx.writers import PgWriter, PsmWriter
    from tests.conftest import make_pg_record, make_psm_record

    psm = tmp_path / "x.psm.parquet"
    with PsmWriter(psm) as writer:
        writer.write_batch([{**make_psm_record(), "protein_accessions": ["sp|P04637|P53_HUMAN"]}])
    normalize_parquet(psm, tmp_path / "out.psm.parquet")
    normalized = pq.read_table(tmp_path / "out.psm.parquet")
    assert normalized.column("protein_accessions").to_pylist() == [["P04637"]]
    assert pq.read_metadata(tmp_path / "out.psm.parquet").metadata[b"identity_source"] == b"derived"

    pg = tmp_path / "x.pg.parquet"
    with PgWriter(pg) as writer:
        header = "sp|P04637|P53_HUMAN"
        peptides = [{"protein_name": header, "peptide_count": 2}]
        writer.write_batch([{**make_pg_record(anchor_protein=header, pg_accessions=[header]), "peptides": peptides}])
    normalize_parquet(pg, tmp_path / "out.pg.parquet")
    (row,) = pq.read_table(tmp_path / "out.pg.parquet").to_pylist()
    assert (row["pg_accessions"], row["peptides"]) == (["P04637"], [{"protein_name": "P04637", "peptide_count": 2}])
    assert pq.read_metadata(tmp_path / "out.pg.parquet").metadata[b"identity_source"] == b"provided"
    assert pq.read_table(tmp_path / "out.pg.parquet").column("pg_id").to_pylist() == pq.read_table(pg).column("pg_id").to_pylist()


def test_the_views_of_a_conversion_are_normalized_and_no_partitioned_one(tmp_path):
    """Every view under the prefix is stripped in place, PSM protein lists included; a site/ folder was there before it."""
    pq.write_table(
        pa.table(
            {
                "anchor_protein": ["sp|CONTAM_P05787|CONTAM_K2C8_HUMAN"],
                "pg_accessions": [["sp|CONTAM_P05787|CONTAM_K2C8_HUMAN", "Q15149"]],
                "pg_names": [["CONTAM_K2C8_HUMAN", "PLEC_HUMAN"]],
            }
        ),
        tmp_path / "openms.pg.parquet",
    )
    psm = tmp_path / "openms.psm.parquet"
    pq.write_table(pa.table({"protein_accessions": [["sp|Q15149|PLEC_HUMAN", "tr|A0A0C4DGB6|A0A0C4DGB6_HUMAN"], None]}), psm)
    part = tmp_path / "site" / "run_file_name=a" / "part-0.parquet"
    part.parent.mkdir(parents=True)
    pq.write_table(pa.table({"anchor_protein": ["sp|Q15149|PLEC_HUMAN"]}), part)

    assert normalize_dataset_accessions(tmp_path, "openms") == 2

    pg = pq.read_table(tmp_path / "openms.pg.parquet")
    assert pg.column("anchor_protein").to_pylist() == ["CONTAM_P05787"]
    assert pg.column("pg_accessions").to_pylist() == [["CONTAM_P05787", "Q15149"]]
    assert pg.column("pg_names").to_pylist() == [["CONTAM_K2C8_HUMAN", "PLEC_HUMAN"]]
    assert pq.read_table(psm).column("protein_accessions").to_pylist() == [["Q15149", "A0A0C4DGB6"], None]
    assert pq.read_table(part).column("anchor_protein").to_pylist() == ["sp|Q15149|PLEC_HUMAN"]


def test_decoy_header_keeps_its_prefix_on_the_bare_accession():
    assert to_bare("DECOY_sp|P04114|APOB_HUMAN") == "DECOY_P04114"
    assert to_bare("DECOY_tr|A0A0C4DGB6|A0A0C4DGB6_HUMAN") == "DECOY_A0A0C4DGB6"
    assert to_bare("DECOY_P04114") == "DECOY_P04114"


def test_psm_list_rewrites_are_counted(tmp_path):
    psm = tmp_path / "x.psm.parquet"
    pq.write_table(pa.table({"protein_accessions": [["sp|P04114|A_HUMAN", "P02768"], ["sp|P04114|A_HUMAN"]]}), psm)
    result = normalize_parquet(psm, psm)
    assert result["accessions_changed"] == 2 and result["distinct_changed"] == 1


def test_pepmap_members_are_normalized_with_the_other_views(tmp_path):
    pq.write_table(
        pa.table({"pg_accessions": pa.array([[{"accession": "sp|P04114|A_HUMAN", "start": 3}]], pa.list_(_MEMBER))}),
        tmp_path / "x.pepmap.parquet",
    )
    assert normalize_dataset_accessions(tmp_path, "x") == 1
    assert pq.read_table(tmp_path / "x.pepmap.parquet").column("pg_accessions").to_pylist() == [
        [{"accession": "P04114", "start": 3}]
    ]


def test_sequence_edit_protein_is_normalized_but_not_its_variant_accession(tmp_path):
    edit = pa.struct(
        [pa.field("protein_accession", pa.string()), pa.field("start", pa.int32()), pa.field("accession", pa.string())]
    )
    pepmap = tmp_path / "x.pepmap.parquet"
    pq.write_table(
        pa.table(
            {
                "sequence_edits": pa.array(
                    [[{"protein_accession": "sp|P04637|P53_HUMAN", "start": 72, "accession": "VAR_005851"}], None], pa.list_(edit)
                )
            }
        ),
        pepmap,
    )
    normalize_parquet(pepmap, pepmap)
    assert pq.read_table(pepmap).column("sequence_edits").to_pylist() == [
        [{"protein_accession": "P04637", "start": 72, "accession": "VAR_005851"}],
        None,
    ]


def test_only_uniprot_headers_are_stripped():
    """Other |-separated identifiers, and sp|/tr| headers without a UniProt accession, are kept as written."""
    for kept in ("gnl|mydb|PROT1", "ref|NP_000537.3|", "sp|MYPROT1|CUSTOM", "tr|contig_12|orf3", "DECOY_sp|abc|x"):
        assert to_bare(kept) == kept
    assert to_bare("sp|P04637-2|P53_HUMAN") == "P04637-2"


def test_cli_rebuilds_the_mudata_view_from_the_normalized_views(tmp_path):
    """normalize-accessions leaves no stale h5mu: its protein axis carries the bare accessions."""
    import mudata as mu
    from click.testing import CliRunner

    from qpx.cli.main import qpx_main
    from qpx.mudata import write_dataset_mudata
    from qpx.writers import FeatureWriter, PgWriter, RunWriter
    from tests.conftest import make_feature_record, make_pg_record, make_run_record

    full = "sp|P04114|APOB_HUMAN"
    intensities = [{"label": "TMT126", "intensity": 100.0}]
    feature = make_feature_record(anchor_protein=full, intensities=intensities)
    feature["pg_accessions"] = [{"accession": full, "start": None, "end": None}]
    with FeatureWriter(tmp_path / "openms.feature.parquet") as writer:
        writer.write_batch([feature])
    with PgWriter(tmp_path / "openms.pg.parquet") as writer:
        writer.write_batch([make_pg_record(anchor_protein=full, pg_accessions=[full], intensities=intensities)])
    run = make_run_record()
    run["samples"] = [{"sample_accession": "S1", "label": "TMT126", "biological_replicate": 1, "technical_replicate": 1}]
    with RunWriter(tmp_path / "openms.run.parquet") as writer:
        writer.write_batch([run])
    assert write_dataset_mudata(tmp_path, "openms") is not None
    assert list(mu.read_h5mu(str(tmp_path / "openms.h5mu")).mod["proteins"].var_names) == [full]

    result = CliRunner().invoke(qpx_main, ["transform", "normalize-accessions", "--dataset", str(tmp_path), "--in-place"])

    assert result.exit_code == 0, result.output
    assert list(mu.read_h5mu(str(tmp_path / "openms.h5mu")).mod["proteins"].var_names) == ["P04114"]


def test_cli_refreshes_an_existing_integrity_record(tmp_path):
    """Recorded checksums are recomputed for the rewritten views, so the record still verifies."""
    import hashlib

    from click.testing import CliRunner

    from qpx.cli.convert.postprocess import _maybe_compute_integrity
    from qpx.cli.main import qpx_main
    from qpx.dataset import Dataset
    from qpx.writers import DatasetWriter, PgWriter
    from tests.conftest import make_dataset_record, make_pg_record

    full = "sp|P04114|APOB_HUMAN"
    with PgWriter(tmp_path / "t.pg.parquet") as writer:
        writer.write_batch([make_pg_record(anchor_protein=full, pg_accessions=[full])])
    with DatasetWriter(tmp_path / "t.dataset.parquet") as writer:
        writer.write_batch([make_dataset_record()])
    _maybe_compute_integrity(tmp_path, "t", True)

    result = CliRunner().invoke(qpx_main, ["transform", "normalize-accessions", "--dataset", str(tmp_path), "--in-place"])

    assert result.exit_code == 0, result.output
    with Dataset(str(tmp_path), file_prefix="t") as ds:
        record = ds.dataset_meta.to_df().iloc[0].to_dict()
    assert dict(record["file_checksums"])["t.pg.parquet"] == hashlib.sha256((tmp_path / "t.pg.parquet").read_bytes()).hexdigest()


@pytest.mark.parametrize("bare", [False, True], ids=["post-pass", "written-bare"])
def test_the_group_id_follows_the_rewritten_members(tmp_path, bare):
    """pg_group_id hashes the stored members, so the pg and feature rows of a rewritten decoy group still join on it."""
    from qpx.core.data.identity import derive_id
    from qpx.transforms.accession_normalizer import written_bare
    from qpx.writers import FeatureWriter, PgWriter
    from tests.conftest import make_feature_record, make_pg_record

    decoy = "DECOY_sp|A6NGW2|STRCL_HUMAN"
    feature = {**make_feature_record(anchor_protein=decoy), "pg_accessions": [{"accession": decoy, "start": None, "end": None}]}
    with written_bare(tmp_path, "x") if bare else contextlib.nullcontext():
        with PgWriter(tmp_path / "x.pg.parquet") as writer:
            writer.write_batch([make_pg_record(anchor_protein=decoy, pg_accessions=[decoy])])
        with FeatureWriter(tmp_path / "x.feature.parquet") as writer:
            writer.write_batch([feature])
        normalize_dataset_accessions(tmp_path, "x")

    for view in ("pg", "feature"):
        table = pq.read_table(tmp_path / f"x.{view}.parquet")
        assert table.column("anchor_protein").to_pylist() == ["DECOY_A6NGW2"]
        assert table.column("pg_group_id").to_pylist() == [derive_id([["DECOY_A6NGW2"]])]


def _unstamped(path):
    """A Parquet file's pages, row groups and footer keys, apart from its uuid and creation date."""
    stamp = (b"uuid", b"creation_date")
    data = path.read_bytes()
    metadata = pq.read_metadata(path)
    keys = []
    for key, value in metadata.metadata.items():
        if key == b"ARROW:schema":
            schema = pa.ipc.read_schema(pa.py_buffer(base64.b64decode(value)))
            value = (schema.remove_metadata(), [item for item in schema.metadata.items() if item[0] not in stamp])
        keys.append((key, None if key in stamp else value))
    groups = [metadata.row_group(index).to_dict() for index in range(metadata.num_row_groups)]
    return data[: -8 - int.from_bytes(data[-8:-4], "little")], groups, keys


@pytest.mark.parametrize(
    "members",
    [
        pa.array([["sp|P02768|ALBU_HUMAN", "P1"], None, ["P01308"]] * 20, pa.list_(pa.string())),
        pa.array(
            [[{"accession": "sp|P02768|ALBU_HUMAN", "start": 3}], None, [{"accession": "P01308", "start": None}]] * 20,
            pa.list_(_MEMBER),
        ),
    ],
    ids=["strings", "structs"],
)
def test_the_members_of_a_sliced_table_are_normalized(members):
    """A table sliced out of a larger one, as a writer may be given, has the members of its own rows mapped."""
    from qpx.transforms.accession_normalizer import _normalize_table, table_changes

    sliced = pa.table({"pg_accessions": members}).slice(21, 30)
    copied = sliced.take(pa.array(range(sliced.num_rows)))
    changes, _ = table_changes(copied)

    assert changes
    assert _normalize_table(sliced, changes).equals(_normalize_table(copied, changes))


@pytest.mark.parametrize("first", ["sp|P04637|P53_HUMAN", "P04637"])
def test_a_view_written_bare_is_the_file_its_normalization_writes(tmp_path, monkeypatch, first):
    """Inside ``written_bare``, a writer stores the file the normalization post-pass makes of its output.

    With an accession to change in the row groups it writes first the writer normalizes each group as
    it writes it; without one it leaves the file to the post-pass. Either way the file is the same.
    """
    from qpx.transforms.accession_normalizer import written_bare
    from qpx.writers import PgWriter
    from tests.conftest import make_pg_record

    monkeypatch.setattr("qpx.writers.encoding.ROW_GROUP_ROWS", 2)
    anchors = [first, "P01308", "P02768", "P05787", "tr|Q15149|PLEC_HUMAN"]
    records = [make_pg_record(anchor_protein=anchor, pg_accessions=[anchor, "P01308"]) for anchor in anchors]
    two_pass, fused = tmp_path / "two_pass", tmp_path / "fused"
    for folder in (two_pass, fused):
        folder.mkdir()
    with PgWriter(two_pass / "x.pg.parquet") as writer:
        writer.write_batch(records)
    assert normalize_dataset_accessions(two_pass, "x") == 1
    written = fused / "x.pg.parquet"
    with written_bare(fused, "x"):
        with PgWriter(written) as writer:
            writer.write_batch(records)
        as_written = pq.read_table(written).column("anchor_protein").to_pylist()
        assert normalize_dataset_accessions(fused, "x") == 1

    # The writer writes its first two row groups at once; only a file with an accession to change in them is written bare.
    assert (as_written[4] == "Q15149") == (first != "P04637")
    assert pq.read_metadata(written).num_row_groups == 3
    assert pq.read_table(written).column("anchor_protein").to_pylist() == ["P04637", "P01308", "P02768", "P05787", "Q15149"]
    assert pq.read_metadata(written).metadata[b"identity_source"] == b"provided"
    assert _unstamped(written) == _unstamped(two_pass / "x.pg.parquet")


def test_feature_positions_and_cross_link_partners_are_normalized(tmp_path):
    """transform site finds pg_positions by the anchor protein, so both take the same spelling."""
    position = pa.struct([pa.field("protein_accession", pa.string()), pa.field("start", pa.int32()), pa.field("end", pa.int32())])
    feature, psm = tmp_path / "x.feature.parquet", tmp_path / "x.psm.parquet"
    pq.write_table(
        pa.table(
            {
                "anchor_protein": ["sp|P12345|ABC_HUMAN"],
                "pg_positions": pa.array(
                    [[{"protein_accession": "sp|P12345|ABC_HUMAN", "start": 10, "end": 12}]], pa.list_(position)
                ),
            }
        ),
        feature,
    )
    pq.write_table(
        pa.table({"protein_accessions": [["sp|P02768|ALBU_HUMAN"]], "partner_protein_accessions": [["sp|P02768|ALBU_HUMAN"]]}),
        psm,
    )

    normalize_parquet(feature, feature)
    normalize_parquet(psm, psm)

    assert pq.read_table(feature).column("pg_positions").to_pylist() == [
        [{"protein_accession": "P12345", "start": 10, "end": 12}]
    ]
    assert pq.read_table(psm).column("partner_protein_accessions").to_pylist() == [["P02768"]]
