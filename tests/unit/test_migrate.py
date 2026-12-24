"""qpxc migrate brings a pre-1.1 dataset to the current specification."""

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.main import qpx_main
from qpx.converters.diann.feature_adapter import _FEATURE_IDENTITY_COMPOSITE
from qpx.core.data.identity import derive_composite_id
from qpx.transforms.accession_normalizer import normalize_parquet
from qpx.transforms.migrate import migrate_dataset
from qpx.version import QPX_SPEC_VERSION
from qpx.writers import ProteoformWriter, PsmWriter, SiteWriter
from tests.conftest import (
    make_feature_record,
    make_pg_record,
    make_psm_record,
    make_sample_record,
    make_xic_record,
    read_view_table,
)
from tests.converters.test_diann_converter import _feature_rows_single_run
from tests.unit.test_site_proteoform import make_proteoform_record, make_site_record

RUN = "run_01"
PROTEIN = "P12345"


def _write(path, rows, creator=b"diann", extra_metadata=None):
    table = pa.Table.from_pylist(rows)
    metadata = {b"qpx_version": b"1.0", b"creator": creator, **(extra_metadata or {})}
    pq.write_table(table.replace_schema_metadata(metadata), path)


@pytest.fixture
def old_dataset(tmp_path):
    """The layout QPX 1.0.2 wrote: no ids, list intensities on pg, 'raw' labels, 0.0 m/z."""
    folder = tmp_path / "old"
    folder.mkdir()
    feature = {
        "sequence": "PEPTMIDEK",
        "peptidoform": "PEPTM(UniMod:35)IDEK",
        "charge": 2,
        "is_decoy": False,
        "calculated_mz": 0.0,
        "observed_mz": 0.0,
        "run_file_name": RUN,
        "scan": [100],
        "anchor_protein": PROTEIN,
        "pg_accessions": [{"accession": PROTEIN, "start": None, "end": None}],
        "intensities": [{"label": "raw", "intensity": 10.0}],
    }
    _write(folder / "old.feature.parquet", [feature])
    pg = {
        "pg_accessions": [PROTEIN],
        "anchor_protein": PROTEIN,
        "run_file_name": RUN,
        "is_decoy": False,
        "peptides": [{"protein_name": PROTEIN, "peptide_count": 1}],
        "intensities": [{"label": "TMT126", "intensity": 1.0}, {"label": "TMT127N", "intensity": 2.0}],
        "additional_intensities": [
            {"label": "TMT126", "intensities": [{"intensity_name": "lfq", "intensity_value": 3.0}]},
            {"label": "TMT127N", "intensities": [{"intensity_name": "lfq", "intensity_value": 4.0}]},
        ],
    }
    _write(
        folder / "old.pg.parquet",
        [pg, {**pg, "pg_accessions": ["Q1"], "anchor_protein": "Q1", "intensities": None, "additional_intensities": None}],
    )
    _write(
        folder / "old.run.parquet",
        [{"run_accession": RUN, "run_file_name": RUN, "samples": [{"sample_accession": "S1", "label": "126"}]}],
    )
    (folder / "old.h5mu").write_bytes(b"not read")
    (folder / "old.sdrf.tsv").write_text("source name\n", encoding="utf-8")
    return folder


def test_a_pre_1_1_pg_is_flattened_and_gets_its_ids(old_dataset, tmp_path):
    out = tmp_path / "new"
    assert migrate_dataset(old_dataset, out)["pg"] == 3

    rows = pq.read_table(out / "old.pg.parquet").to_pylist()
    assert [(row["anchor_protein"], row["label"], row["intensity"]) for row in rows] == [
        (PROTEIN, "TMT126", 1.0),
        (PROTEIN, "TMT127N", 2.0),
        ("Q1", None, None),
    ]
    assert all(row["grouped_runs"] == [RUN] for row in rows)
    assert rows[1]["additional_intensities"] == [
        {"label": "TMT127N", "intensities": [{"intensity_name": "maxlfq", "intensity_value": 4.0}]}
    ]
    assert rows[0]["pg_id"] == derive_composite_id(rows[0], ("pg_accessions", "grouped_runs", "label"))
    assert pq.read_schema(out / "old.pg.parquet").metadata[b"qpx_version"] == QPX_SPEC_VERSION.encode()


def test_a_feature_takes_the_producers_composite_and_canonical_values(old_dataset, tmp_path):
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    row = pq.read_table(out / "old.feature.parquet").to_pylist()[0]
    assert row["peptidoform"] == "PEPTM[UNIMOD:35]IDEK"
    assert row["intensities"] == [{"label": "LFQ", "intensity": 10.0}]
    assert row["observed_mz"] is None
    assert row["calculated_mz"] is None
    footer = pq.read_schema(out / "old.feature.parquet").metadata
    assert footer[b"identity_composite"] == ",".join(_FEATURE_IDENTITY_COMPOSITE).encode()
    assert row["is_library_decoy"] is False
    assert row["feature_id"] == derive_composite_id(row, _FEATURE_IDENTITY_COMPOSITE)


def _diann_migration_features(tmp_path):
    """Current converter output and the caret-bearing peptidoforms older releases wrote."""
    current = tmp_path / "current"
    current.mkdir()
    common = {"Run": RUN, "Protein.Group": PROTEIN, "Precursor.Charge": 2, "Q.Value": 0.001, "Precursor.Quantity": 100.0}
    inputs = [("PEPTIDEK", "PEPTIDEK", 0), ("^PEPTIDEK", "PEPTIDEK", 1), ("^(UniMod:1)MEPSM(UniMod:35)K", "MEPSMK", 1)]
    report = [
        {**common, "Modified.Sequence": modified, "Stripped.Sequence": sequence, "Precursor.Id": f"{modified}2", "Decoy": decoy}
        for modified, sequence, decoy in inputs
    ]
    expected = _feature_rows_single_run(current, report)
    old_peptidoforms = {
        ("PEPTIDEK", False): "PEPTIDEK",
        ("PEPTIDEK", True): "^PEPTIDEK",
        ("MEPSMK", True): "^[UNIMOD:1]MEPSM[UNIMOD:35]K",
    }
    fields = ("sequence", "charge", "run_file_name", "is_decoy", "scan", "calculated_mz", "observed_mz")
    legacy = [
        {**{name: row[name] for name in fields}, "peptidoform": old_peptidoforms[row["sequence"], row["is_decoy"]]}
        for row in expected
    ]
    return expected, legacy


def _write_legacy_feature_references(folder, feature):
    """Write PSM, fragment and trace references to one old DIA-NN library decoy."""
    psm = {**make_psm_record(is_decoy=True), "psm_id": 1, "feature_id": feature["feature_id"]}
    _write(folder / "old.psm.parquet", [psm])
    fragment = {
        "feature_id": feature["feature_id"],
        "run_file_name": RUN,
        "peptidoform": "PEPTIDEK",
        "charge": 2,
        "fragment_index": 1,
    }
    _write(folder / "old.fragment.parquet", [fragment])
    _write(folder / "old.xic.parquet", [make_xic_record(feature["feature_id"])])


@pytest.mark.parametrize("composite", [None, b"peptidoform,charge,run_file_name"], ids=["qpx-1.0.x", "qpx-1.3.0"])
def test_diann_migration_matches_a_new_conversion(tmp_path, composite):
    """Both legacy layouts recover the current target and library-decoy identities and links."""
    expected, legacy = _diann_migration_features(tmp_path)
    source = tmp_path / "old"
    source.mkdir()
    metadata = {b"qpx_version": b"1.0.2" if composite is None else b"1.2"}
    if composite is not None:
        metadata[b"identity_composite"] = composite
        for row in legacy:
            row["feature_id"] = derive_composite_id(row, tuple(composite.decode().split(",")))
        _write_legacy_feature_references(source, next(row for row in legacy if row["peptidoform"] == "^PEPTIDEK"))
    _write(source / "old.feature.parquet", legacy, extra_metadata=metadata)
    output = tmp_path / "migrated"
    migrate_dataset(source, output)

    columns = ["feature_id", "peptidoform", "is_decoy", "is_library_decoy"]
    migrated = pq.read_table(output / "old.feature.parquet", columns=columns).to_pylist()
    assert migrated == [{name: row[name] for name in columns} for row in expected]
    footer = pq.read_schema(output / "old.feature.parquet").metadata
    assert footer[b"identity_composite"] == ",".join(_FEATURE_IDENTITY_COMPOSITE).encode()
    if composite is not None:
        library_id = next(row["feature_id"] for row in migrated if row["peptidoform"] == "PEPTIDEK" and row["is_library_decoy"])
        for view in ("psm", "fragment"):
            assert pq.read_table(output / f"old.{view}.parquet").column("feature_id").to_pylist() == [library_id]
        trace = pq.read_table(output / "old.xic.parquet").to_pylist()[0]
        assert trace["feature_ids"] == [library_id]
        assert trace["feature_scores"][0]["feature_id"] == library_id
    repeated = tmp_path / "repeated"
    migrate_dataset(output, repeated)
    assert pq.read_table(repeated / "old.feature.parquet", columns=columns).to_pylist() == migrated


def test_a_non_diann_feature_keeps_its_declared_composite(tmp_path):
    """A native OpenMS producer keeps its own declared composite during migration."""
    source = tmp_path / "old"
    source.mkdir()
    composite = ("peptidoform", "charge", "run_file_name", "scan")
    _write(
        source / "old.feature.parquet",
        [make_feature_record()],
        creator=b"openms",
        extra_metadata={b"identity_composite": ",".join(composite).encode()},
    )
    output = tmp_path / "migrated"
    migrate_dataset(source, output)
    table = pq.read_table(output / "old.feature.parquet")
    assert table.schema.metadata[b"identity_composite"] == ",".join(composite).encode()
    row = table.to_pylist()[0]
    assert row["feature_id"] == derive_composite_id(row, composite)


def test_labels_of_runs_become_canonical_and_only_views_are_rewritten(old_dataset, tmp_path):
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    assert pq.read_table(out / "old.run.parquet").to_pylist()[0]["samples"][0]["label"] == "TMT126"
    assert (out / "old.sdrf.tsv").exists()
    assert not (out / "old.h5mu").exists()


def test_a_blank_sdrf_cell_is_no_modification_of_a_run(old_dataset, tmp_path):
    """QPX before 1.1.6 wrote each blank modification parameter of the SDRF as one without a name."""
    fixed = {"accession": "UNIMOD:4", "name": "Carbamidomethyl", "fixed": True, "position": None, "target_amino_acid": "C"}
    blank = {"accession": "", "name": "", "fixed": False, "position": None, "target_amino_acid": None}
    (run,) = pq.read_table(old_dataset / "old.run.parquet").to_pylist()
    rows = [{**run, "modification_parameters": given} for given in ([fixed, blank, blank], [blank])]
    _write(old_dataset / "old.run.parquet", rows)
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    parameters = pq.read_table(out / "old.run.parquet").column("modification_parameters").to_pylist()
    assert parameters == [[{**fixed, "mass_delta": None}], None]


SPECTRUM = {
    "ms_level": 2,
    "centroid": True,
    "scan_start_time": 1.5,
    "ion_injection_time": 12.5,
    "total_ion_current": 9.0,
    "mz": [100.0],
    "intensity": [9.0],
}


def _migrated_spectra(source, target, rows):
    _write(source / "old.mz.parquet", [{**SPECTRUM, **row} for row in rows])
    migrate_dataset(source, target)
    return pq.read_table(target / "old.mz.parquet").to_pylist()


def test_a_spectrum_without_an_injection_time_has_none(old_dataset, tmp_path):
    """QPX before 1.2.0 wrote 0 where the file names no ion injection time."""
    times = {1: 0.0, 2: 12.5}
    old = [{"id": f"run1:scan={scan}", "scan": scan, "ion_injection_time": time} for scan, time in times.items()]
    rows = _migrated_spectra(old_dataset, tmp_path / "new", old)
    assert [(row["scan"], row["ion_injection_time"]) for row in rows] == [([1], None), ([2], 12.5)]


@pytest.mark.parametrize(
    ("native_id", "scan", "expected"),
    [
        ("controllerType=0 controllerNumber=1 scan=7", 7, [7]),
        ("frame=120 scan=475", 475, [120, 475]),
        ("sample=1 period=1 cycle=2740 experiment=10", None, [1, 1, 2740, 10]),
        ("spectrum=5", None, [5]),
        ("spectrum five", 5, [5]),
        ("spectrum five", None, None),
    ],
)
def test_the_scan_of_a_spectrum_has_every_number_of_its_native_id(old_dataset, tmp_path, native_id, scan, expected):
    """QPX before 1.1.6 wrote only the number after ``scan=``."""
    # A second row keeps the column of integers, as those files have it.
    rows = [{"id": f"run1:{native_id}", "scan": scan}, {"id": "run1:scan=1", "scan": 1}]
    (row, _) = _migrated_spectra(old_dataset, tmp_path / "new", [{"run_file_name": "run1", **row} for row in rows])
    assert (row["run_file_name"], row["scan"]) == ("run1", expected)


@pytest.mark.parametrize(("spectrum", "run"), [("run1:scan=7", "run1"), ("scan=7", None)])
def test_a_spectrum_of_qpx_1_0_takes_the_run_and_scan_of_its_id(old_dataset, tmp_path, spectrum, run):
    (row,) = _migrated_spectra(old_dataset, tmp_path / "new", [{"id": spectrum}])
    assert (row["run_file_name"], row["scan"]) == (run, [7])


def test_a_psm_follows_the_new_feature_id(old_dataset, tmp_path):
    feature = pq.read_table(old_dataset / "old.feature.parquet").to_pylist()[0]
    _write(old_dataset / "old.feature.parquet", [{**feature, "feature_id": 7}])
    psm = {key: feature[key] for key in ("sequence", "peptidoform", "charge", "is_decoy", "run_file_name", "scan")}
    _write(old_dataset / "old.psm.parquet", [{**psm, "psm_id": 1, "feature_id": 7}])
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    new_id = pq.read_table(out / "old.feature.parquet").to_pylist()[0]["feature_id"]
    row = pq.read_table(out / "old.psm.parquet").to_pylist()[0]
    assert new_id != 7
    assert row["feature_id"] == new_id
    assert row["psm_id"] != 1


def test_a_view_without_rows_writes_no_file(old_dataset, tmp_path):
    """A feature file without rows, as andes writes for a quantification that kept none, is left out."""
    feature = pq.read_table(old_dataset / "old.feature.parquet")
    pq.write_table(feature.slice(0, 0), old_dataset / "old.feature.parquet")
    psm = {key: feature.to_pylist()[0][key] for key in ("sequence", "peptidoform", "charge", "is_decoy", "run_file_name", "scan")}
    _write(old_dataset / "old.psm.parquet", [{**psm, "psm_id": 1, "feature_id": 7}])
    out = tmp_path / "new"
    written = migrate_dataset(old_dataset, out)

    assert (written["feature"], written["psm"]) == (0, 1)
    assert not (out / "old.feature.parquet").exists()


def test_a_trace_follows_the_new_feature_id(old_dataset, tmp_path):
    """xic.feature_ids and feature_scores[].feature_id take the new feature_id."""
    feature = pq.read_table(old_dataset / "old.feature.parquet").to_pylist()[0]
    _write(old_dataset / "old.feature.parquet", [{**feature, "feature_id": 7}])
    _write(old_dataset / "old.xic.parquet", [make_xic_record(7, peptidoform=feature["peptidoform"], run_file_name=RUN)])
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    new_id = pq.read_table(out / "old.feature.parquet").to_pylist()[0]["feature_id"]
    row = pq.read_table(out / "old.xic.parquet").to_pylist()[0]
    assert new_id != 7
    assert row["feature_ids"] == [new_id]
    assert [score["feature_id"] for score in row["feature_scores"]] == [new_id]


def test_a_trace_score_keeps_the_id_of_a_feature_the_view_lacks(old_dataset, tmp_path):
    """feature_scores[].feature_id cannot be null, so it keeps an id that no feature has; feature_ids drops it."""
    _write(old_dataset / "old.xic.parquet", [make_xic_record(7, run_file_name=RUN)])
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    row = pq.read_table(out / "old.xic.parquet").to_pylist()[0]
    assert row["feature_ids"] == [None]
    assert [score["feature_id"] for score in row["feature_scores"]] == [7]


def test_traces_keep_their_selection(old_dataset, tmp_path):
    """The footer keys of the trace selection are copied with the traces."""
    selection = {b"xic_selection": b"all", b"xic_window": b"full", b"transition_format": b"mzPAF"}
    _write(old_dataset / "old.xic.parquet", [make_xic_record(7, run_file_name=RUN)], extra_metadata=selection)
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    footer = pq.read_schema(out / "old.xic.parquet").metadata
    assert {key: footer.get(key) for key in selection} == selection


def test_a_site_follows_the_new_pg_and_psm_ids(old_dataset, tmp_path):
    """relayout numbers ids 1, 2, ...; migrate derives them again, and the site's links follow."""
    feature = pq.read_table(old_dataset / "old.feature.parquet").to_pylist()[0]
    psm = {key: feature[key] for key in ("sequence", "peptidoform", "charge", "is_decoy", "run_file_name", "scan")}
    _write(old_dataset / "old.psm.parquet", [{**psm, "psm_id": 1}])
    pg = {
        "pg_id": 1,
        "pg_accessions": [PROTEIN],
        "anchor_protein": PROTEIN,
        "grouped_runs": [RUN],
        "is_decoy": False,
        "peptides": [{"protein_name": PROTEIN, "peptide_count": 1}],
    }
    _write(old_dataset / "old.pg.parquet", [pg])
    site = {
        "protein_accession": PROTEIN,
        "position": 5,
        "amino_acid": "M",
        "modification_name": "Oxidation",
        "modification_accession": "UNIMOD:35",
        "mass_delta": 15.994915,
        "grouped_runs": [RUN],
        "pg_id": 1,
        "best_psm_id": 1,
        "is_decoy": False,
    }
    _write(old_dataset / "old.site.parquet", [site])
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    pg_id = pq.read_table(out / "old.pg.parquet").column("pg_id")[0].as_py()
    psm_id = pq.read_table(out / "old.psm.parquet").column("psm_id")[0].as_py()
    row = pq.read_table(out / "old.site.parquet").to_pylist()[0]
    assert 1 not in (pg_id, psm_id)
    assert (row["pg_id"], row["best_psm_id"]) == (pg_id, psm_id)


def test_a_mzidentml_psm_id_is_kept(old_dataset, tmp_path):
    """mzIdentML PSM ids cannot be reproduced from the persisted composite columns."""
    feature = pq.read_table(old_dataset / "old.feature.parquet").to_pylist()[0]
    psm = {key: feature[key] for key in ("sequence", "peptidoform", "charge", "is_decoy", "run_file_name", "scan")}
    _write(
        old_dataset / "old.psm.parquet",
        [{**psm, "psm_id": 11}],
        creator=b"mzidentml",
        extra_metadata={b"identity_source": b"provided"},
    )
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    assert pq.read_table(out / "old.psm.parquet").to_pylist()[0]["psm_id"] == 11


def test_relayouted_ids_are_derived_again_and_references_follow(dataset_dir, tmp_path):
    """Migration re-hashes ordinal PSM ids and follows feature, site and proteoform links."""
    feature = pq.read_table(dataset_dir / "exp.feature.parquet").to_pylist()[0]
    pg_id = pq.read_table(dataset_dir / "exp.pg.parquet").column("pg_id")[0].as_py()
    with PsmWriter(dataset_dir / "exp.psm.parquet", creator="diann") as writer:
        writer.write_batch([{**make_psm_record(), "feature_id": feature["feature_id"]}])
    psm_id = pq.read_table(dataset_dir / "exp.psm.parquet").column("psm_id")[0].as_py()
    for view, writer_class, record in (
        ("site", SiteWriter, make_site_record(protein_accession=PROTEIN, family=PROTEIN)),
        ("proteoform", ProteoformWriter, make_proteoform_record(family=PROTEIN, accession=f"{PROTEIN}-1", kind="isoform")),
    ):
        with writer_class(dataset_dir / f"exp.{view}.parquet") as writer:
            writer.write_batch([{**record, "pg_id": pg_id, "best_psm_id": psm_id}])

    folder = tmp_path / "sorted"
    result = CliRunner().invoke(
        qpx_main,
        ["transform", "relayout", "--dataset", str(dataset_dir), "--output-folder", str(folder)],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output
    assert pq.read_table(folder / "exp.psm.parquet").column("psm_id").to_pylist() == [1]
    out = tmp_path / "new"
    migrate_dataset(folder, out)

    for view, id_column in (("feature", "feature_id"), ("pg", "pg_id"), ("psm", "psm_id")):
        path = out / f"exp.{view}.parquet"
        table = pq.read_table(path)
        footer = pq.read_metadata(path).metadata
        assert footer[b"identity_source"] == b"derived"
        composite = tuple(footer[b"identity_composite"].decode().split(","))
        assert table.column(id_column).to_pylist() == [derive_composite_id(row, composite) for row in table.to_pylist()]
    psm = pq.read_table(out / "exp.psm.parquet").to_pylist()[0]
    features = pq.read_table(out / "exp.feature.parquet").to_pylist()
    assert psm["feature_id"] == next(row["feature_id"] for row in features if row["sequence"] == psm["sequence"])
    pg_id = pq.read_table(out / "exp.pg.parquet").column("pg_id")[0].as_py()
    for view in ("site", "proteoform"):
        row = pq.read_table(out / f"exp.{view}.parquet").to_pylist()[0]
        assert (row["pg_id"], row["best_psm_id"]) == (pg_id, psm["psm_id"])


def test_the_command_refuses_an_existing_folder(old_dataset, tmp_path):
    out = tmp_path / "exists"
    out.mkdir()
    result = CliRunner().invoke(qpx_main, ["migrate", "--dataset", str(old_dataset), "--output-folder", str(out)])
    assert result.exit_code != 0
    assert "exists" in result.output


def test_a_partitioned_view_is_refused_before_anything_is_written(old_dataset, tmp_path):
    PsmWriter.write_partitioned(pa.Table.from_pylist([make_psm_record()]), old_dataset / "psm")
    out = tmp_path / "new"

    result = CliRunner().invoke(qpx_main, ["migrate", "--dataset", str(old_dataset), "--output-folder", str(out)])

    assert result.exit_code != 0
    assert "Partitioned psm" in result.output
    assert not out.exists()


def _lfq_feature(**values):
    return {**make_feature_record(intensities=[{"label": "LFQ", "intensity": 10.0}]), **values}


def _composite(path):
    return tuple(pq.read_schema(path).metadata[b"identity_composite"].decode().split(","))


def test_accessions_and_modifications_take_the_converters_spelling(tmp_path):
    """UniProt headers become bare accessions before ids are derived; a modification gets its title and accession,
    and the sequence is read from the peptidoform."""
    source = tmp_path / "old"
    source.mkdir()
    header = f"sp|{PROTEIN}|TEST_HUMAN"
    modifications = [
        {"name": "Oxidation", "accession": None, "positions": [{"position": 5, "amino_acid": "M", "scores": None}]},
        {"name": "UNIMOD:4", "accession": "UNIMOD:4", "positions": [{"position": 7, "amino_acid": "C", "scores": None}]},
    ]
    feature = _lfq_feature(
        sequence="PEPTMOXIDATIONICCARBAMIDOMETHYLEK",
        missed_cleavages=1,
        peptidoform="PEPTM[Oxidation]IC[Carbamidomethyl]EK",
        modifications=modifications,
        anchor_protein=header,
        pg_accessions=[{"accession": header, "start": None, "end": None}],
    )
    _write(source / "old.feature.parquet", [feature], creator=b"quantms-msstats")
    pg = make_pg_record(anchor_protein=header, pg_accessions=[header, "REV__sp|Q00402|NUM1_YEAST"])
    pg["peptides"] = [{"protein_name": name, "peptide_count": 2} for name in pg["pg_accessions"]]
    _write(source / "old.pg.parquet", [pg], creator=b"quantms")
    out = tmp_path / "new"
    migrate_dataset(source, out)

    row = pq.read_table(out / "old.feature.parquet").to_pylist()[0]
    assert row["anchor_protein"] == PROTEIN
    assert (row["sequence"], row["peptidoform"], row["missed_cleavages"]) == ("PEPTMICEK", "PEPTM[UNIMOD:35]IC[UNIMOD:4]EK", None)
    assert [entry["accession"] for entry in row["pg_accessions"]] == [PROTEIN]
    assert [(entry["name"], entry["accession"]) for entry in row["modifications"]] == [
        ("Oxidation", "UNIMOD:35"),
        ("Carbamidomethyl", "UNIMOD:4"),
    ]
    group = pq.read_table(out / "old.pg.parquet").to_pylist()[0]
    assert (group["anchor_protein"], group["pg_accessions"]) == (PROTEIN, [PROTEIN, "REV__Q00402"])
    assert [entry["protein_name"] for entry in group["peptides"]] == group["pg_accessions"]
    assert group["pg_names"] == ["TEST_HUMAN", "NUM1_YEAST"]
    assert group["pg_id"] == derive_composite_id(group, _composite(out / "old.pg.parquet"))


def test_a_diann_feature_takes_the_current_intensity_names(tmp_path):
    """Specification 1.3 renamed two intensities."""
    source = tmp_path / "old"
    source.mkdir()
    names = [("maxlfq", 3.0), ("precursor_normalised", 2.0), ("ms1_area", 1.0)]
    feature = _lfq_feature(
        additional_intensities=[
            {"label": "LFQ", "intensities": [{"intensity_name": name, "intensity_value": value} for name, value in names]}
        ],
    )
    _write(source / "old.feature.parquet", [feature], extra_metadata={b"qpx_version": b"1.2"})
    out = tmp_path / "new"
    migrate_dataset(source, out)

    row = pq.read_table(out / "old.feature.parquet").to_pylist()[0]
    entries = row["additional_intensities"][0]["intensities"]
    assert [entry["intensity_name"] for entry in entries] == ["pg_maxlfq", "normalize_intensity", "ms1_area"]


@pytest.mark.parametrize(
    ("times", "expected"),
    [
        ({"rt": 120.0, "rt_start": 118.0}, (None, 120.0)),
        ({"rt": 90.0, "rt_start": 118.0, "rt_aligned": 120.0}, (90.0, 120.0)),
        # Of a report without calibrated times.
        ({"rt": 90.0}, (90.0, None)),
    ],
)
def test_the_calibrated_time_of_a_maxquant_feature_is_its_rt_aligned(tmp_path, times, expected):
    """QPX before 1.4.0 wrote it as rt, and the raw time nowhere."""
    source = tmp_path / "old"
    source.mkdir()
    feature = {**_lfq_feature(), "rt": None, "rt_start": None, "rt_aligned": None, **times}
    _write(source / "old.feature.parquet", [feature], creator=b"maxquant", extra_metadata={b"qpx_version": b"1.4"})
    migrate_dataset(source, tmp_path / "new")
    migrate_dataset(tmp_path / "new", tmp_path / "again")
    for folder in ("new", "again"):
        (row,) = pq.read_table(tmp_path / folder / "old.feature.parquet", columns=["rt", "rt_aligned"]).to_pylist()
        assert (row["rt"], row["rt_aligned"]) == expected


@pytest.mark.parametrize(
    ("creator", "old", "new"),
    [
        (b"maxquant", {"rt": "Calibrated retention time"}, {"rt": None, "rt_aligned": "Calibrated retention time"}),
        # Of a merge with a dataset of QPX 1.4.0.
        (
            b"maxquant",
            {"rt": "Calibrated retention time;Retention time", "rt_aligned": "Calibrated retention time"},
            {"rt": "Retention time", "rt_aligned": "Calibrated retention time"},
        ),
        (b"maxquant", {"rt": "Retention time"}, {"rt": "Retention time"}),
        (b"qpx", {"rt": "Calibrated retention time"}, {"rt": "Calibrated retention time"}),
    ],
)
def test_the_ontology_names_the_calibrated_time_as_the_source_of_rt_aligned(tmp_path, creator, old, new):
    source = tmp_path / "old"
    source.mkdir()
    _write(source / "old.feature.parquet", [_lfq_feature()], creator=creator, extra_metadata={b"qpx_version": b"1.2"})
    rows = [_ontology_row(field, "feature", source=column, tool="MaxQuant") for field, column in old.items()]
    _write(source / "old.ontology.parquet", rows)
    migrate_dataset(source, tmp_path / "new")
    rows = pq.read_table(tmp_path / "new" / "old.ontology.parquet").to_pylist()
    times = {row["field_name"]: row for row in rows if row["field_name"] in ("rt", "rt_aligned")}
    assert {field: row["source_column_name"] for field, row in times.items()} == new
    assert times["rt"]["ontology_accession"] == "MS:1000894"
    assert all(row["ontology_accession"] is None for field, row in times.items() if field == "rt_aligned")


@pytest.mark.parametrize(
    ("view", "old", "new"),
    [
        # Of Spectronaut by QPX before 1.4.0 and of MaxQuant.
        (
            "pg",
            {"qvalue": ("PG.Qvalue", "Spectronaut"), "global_qvalue": ("Q-value", "MaxQuant")},
            {"global_qvalue": ("PG.Qvalue;Q-value", "MaxQuant;Spectronaut")},
        ),
        # Of Spectronaut and of DIA-NN by QPX before 1.1.2.
        (
            "pg",
            {"qvalue": ("PG.Q.Value;PG.Qvalue", "DIA-NN;Spectronaut"), "global_qvalue": ("Global.PG.Q.Value", "DIA-NN")},
            {"global_qvalue": ("Global.PG.Q.Value;PG.Qvalue", "DIA-NN;Spectronaut")},
        ),
        # Of MaxQuant by QPX 1.3.0 and 1.4.0, and of Spectronaut.
        (
            "feature",
            {
                "rt": ("Calibrated retention time;EG.ApexRT;Retention time", "MaxQuant;Spectronaut"),
                "rt_aligned": ("Calibrated retention time", "MaxQuant"),
            },
            {
                "rt": ("EG.ApexRT;Retention time", "MaxQuant;Spectronaut"),
                "rt_aligned": ("Calibrated retention time", "MaxQuant;Spectronaut"),
            },
        ),
        # Of Spectronaut by QPX before 1.4.0, whose score qvalue moves, and of DIA-NN since QPX 1.1.3.
        (
            "feature",
            {"qvalue": ("EG.Qvalue", "Spectronaut"), "precursor_qvalue": ("Q.Value", "DIA-NN")},
            {"precursor_qvalue": ("EG.Qvalue;Q.Value", "DIA-NN;Spectronaut")},
        ),
    ],
    ids=["global-qvalue", "joined-columns", "rt-aligned", "moved-score"],
)
def test_the_ontology_of_a_merge_has_one_row_for_a_field_under_two_names(tmp_path, view, old, new):
    source = tmp_path / "old"
    source.mkdir()
    row = _lfq_feature() if view == "feature" else {**make_pg_record(anchor_protein=PROTEIN), "global_qvalue": 0.001}
    for number, creator in enumerate((b"maxquant", b"spectronaut"), 1):
        _write(source / f"old-{number}.{view}.parquet", [row], creator=creator, extra_metadata={b"qpx_version": b"1.2"})
    rows = [_ontology_row(field, view, source=column, tool=tool) for field, (column, tool) in old.items()]
    _write(source / "old.ontology.parquet", rows)
    migrate_dataset(source, tmp_path / "new")
    rows = [row for row in pq.read_table(tmp_path / "new" / "old.ontology.parquet").to_pylist() if row["source_column_name"]]
    assert {row["field_name"]: (row["source_column_name"], row["source_tool"]) for row in rows} == new


@pytest.mark.parametrize(("old", "new"), [("TMT10-126", "TMT126"), ("TMT18-131C", "TMT131C"), ("precursor_area", "LFQ")])
def test_a_cdap_label_becomes_canonical(tmp_path, old, new):
    """Before QPX 1.4.0 CDAP datasets kept the names of its report columns as labels."""
    source = tmp_path / "old"
    source.mkdir()
    feature = _lfq_feature(intensities=[{"label": old, "intensity": 10.0}])
    _write(source / "old.feature.parquet", [feature], creator=b"cdap", extra_metadata={b"qpx_version": b"1.2"})
    run = {"run_accession": RUN, "run_file_name": RUN, "samples": [{"sample_accession": "S1", "label": old}]}
    _write(source / "old.run.parquet", [run], creator=b"cdap", extra_metadata={b"qpx_version": b"1.2"})
    out = tmp_path / "new"
    migrate_dataset(source, out)

    (feature,), (run,) = (pq.read_table(out / f"old.{view}.parquet").to_pylist() for view in ("feature", "run"))
    assert [entry["label"] for entry in (*feature["intensities"], *run["samples"])] == [new, new]


@pytest.mark.parametrize(("creator", "name"), [(b"diann", "irt"), (b"spectronaut", "empirical_irt")])
def test_an_irt_kept_in_cv_params_moves_to_its_column(tmp_path, creator, name):
    """Files written before feature.irt kept DIA-NN iRT and Spectronaut EG.iRTEmpirical among cv_params."""
    source = tmp_path / "old"
    source.mkdir()
    params = [{"cv_name": name, "cv_value": "41.25"}, {"cv_name": "proteotypic", "cv_value": "1"}]
    rows = [_lfq_feature(cv_params=params), _lfq_feature(sequence="PEPTIDER", peptidoform="PEPTIDER", cv_params=params[1:])]
    _write(source / "old.feature.parquet", rows, creator=creator, extra_metadata={b"qpx_version": b"1.1"})
    out = tmp_path / "new"
    migrate_dataset(source, out)

    migrated = pq.read_table(out / "old.feature.parquet", columns=["sequence", "irt", "cv_params"]).to_pylist()
    by_sequence = {row["sequence"]: row for row in migrated}
    assert by_sequence["PEPTIDEK"]["irt"] == pytest.approx(41.25)
    assert by_sequence["PEPTIDER"]["irt"] is None
    assert all([entry["cv_name"] for entry in row["cv_params"]] == ["proteotypic"] for row in migrated)


def test_a_compensation_voltage_kept_in_cv_params_moves_to_its_column(tmp_path):
    """FragPipe psm files written before psm.compensation_voltage kept the FAIMS CV among cv_params."""
    source = tmp_path / "old"
    source.mkdir()
    termini = {"cv_name": "number_of_enzymatic_termini", "cv_value": "2"}
    rows = [
        {**make_psm_record(), "cv_params": [termini, {"cv_name": "compensation_voltage", "cv_value": "-45.0"}]},
        {**make_psm_record(sequence="PEPTIDER", peptidoform="PEPTIDER"), "cv_params": [termini]},
    ]
    _write(source / "old.psm.parquet", rows, creator=b"fragpipe", extra_metadata={b"qpx_version": b"1.2"})
    out = tmp_path / "new"
    migrate_dataset(source, out)

    migrated = read_view_table(out / "old.psm.parquet").to_pylist()
    by_sequence = {row["sequence"]: row for row in migrated}
    assert by_sequence["PEPTIDEK"]["compensation_voltage"] == pytest.approx(-45.0)
    assert by_sequence["PEPTIDER"]["compensation_voltage"] is None
    assert all([entry["cv_name"] for entry in row["cv_params"]] == ["number_of_enzymatic_termini"] for row in migrated)


def test_a_diann_feature_drops_zero_ion_mobility_and_the_repeated_quantity_quality(tmp_path):
    """Writer 1.1 kept DIA-NN's 0 for data without ion mobility, and Quantity.Quality also as a cv string."""
    source = tmp_path / "old"
    source.mkdir()
    quality = float(np.float32(0.82203466))
    scores = [{"score_name": "diann_quantity_quality", "score_value": quality, "higher_better": True}]

    def params(quantification):
        return [
            {"cv_name": "precursor_quantification_score", "cv_value": quantification},
            {"cv_name": "predicted_im", "cv_value": "0.0"},
            {"cv_name": "predicted_iim", "cv_value": "0.0"},
            {"cv_name": "iim", "cv_value": "1.1461371"},
        ]

    rows = [
        _lfq_feature(ion_mobility=0.0, additional_scores=scores, cv_params=params("0.82203466")),
        _lfq_feature(
            sequence="PEPTIDER", peptidoform="PEPTIDER", ion_mobility=0.95, additional_scores=scores, cv_params=params("0.5")
        ),
    ]
    _write(source / "old.feature.parquet", rows, extra_metadata={b"qpx_version": b"1.1"})
    out = tmp_path / "new"
    migrate_dataset(source, out)

    migrated = pq.read_table(out / "old.feature.parquet", columns=["sequence", "ion_mobility", "cv_params"]).to_pylist()
    by_sequence = {row["sequence"]: row for row in migrated}
    assert by_sequence["PEPTIDEK"]["ion_mobility"] is None
    assert by_sequence["PEPTIDER"]["ion_mobility"] == pytest.approx(0.95)
    assert [entry["cv_name"] for entry in by_sequence["PEPTIDEK"]["cv_params"]] == ["iim"]
    assert [entry["cv_name"] for entry in by_sequence["PEPTIDER"]["cv_params"]] == ["precursor_quantification_score", "iim"]


@pytest.mark.parametrize(("name", "spec"), [("pg_qvalue", b"1.1"), ("qvalue", b"1.0.2")])
def test_a_diann_pg_drops_the_score_repeating_its_pg_qvalue(tmp_path, name, spec):
    """Writer 1.1 repeated a DIA-NN pg_qvalue as the score pg_qvalue, 1.0.2 as qvalue; a score with another value is kept."""
    source = tmp_path / "old"
    source.mkdir()

    def pg(anchor, score):
        scores = [
            {"score_name": name, "score_value": score, "higher_better": False},
            {"score_name": "pg_pep", "score_value": 0.2, "higher_better": False},
        ]
        return {**make_pg_record(anchor_protein=anchor), "pg_qvalue": 0.01, "additional_scores": scores}

    _write(source / "old.pg.parquet", [pg(PROTEIN, 0.01), pg("Q1", 0.02)], extra_metadata={b"qpx_version": spec})
    out = tmp_path / "new"
    migrate_dataset(source, out)

    migrated = pq.read_table(out / "old.pg.parquet", columns=["anchor_protein", "additional_scores"]).to_pylist()
    names = {row["anchor_protein"]: [score["score_name"] for score in row["additional_scores"]] for row in migrated}
    assert names == {PROTEIN: ["pg_pep"], "Q1": [name, "pg_pep"]}


@pytest.mark.parametrize("filled", [{}, {"precursor_qvalue": 0.004}], ids=["converted", "rewritten"])
def test_a_diann_1_0_2_feature_moves_the_score_qvalue_to_precursor_qvalue(tmp_path, filled):
    """Writer 1.0.2 kept DIA-NN's Q.Value as the score qvalue, with the PSM-level term in the ontology view.

    A rewrite through a writer fills the column and keeps the score.
    """
    source = tmp_path / "old"
    source.mkdir()
    scores = [
        {"score_name": "qvalue", "score_value": 0.004, "higher_better": False},
        {"score_name": "diann_evidence", "score_value": 1.5, "higher_better": True},
    ]
    feature = {**_lfq_feature(additional_scores=scores), **filled}
    _write(source / "old.feature.parquet", [feature], extra_metadata={b"qpx_version": b"1.0.2"})
    _write(
        source / "old.ontology.parquet",
        [_ontology_row("qvalue", "feature", "PSM-level q-value", "MS:1002354", "Q.Value", "DIA-NN")],
    )
    out = tmp_path / "new"
    migrate_dataset(source, out)

    (row,) = pq.read_table(out / "old.feature.parquet", columns=["precursor_qvalue", "additional_scores"]).to_pylist()
    assert row["precursor_qvalue"] == pytest.approx(0.004)
    assert [score["score_name"] for score in row["additional_scores"]] == ["diann_evidence"]
    fields = {(entry["field_name"], entry["view"]) for entry in pq.read_table(out / "old.ontology.parquet").to_pylist()}
    assert ("qvalue", "feature") not in fields


@pytest.mark.parametrize("moved", [True, False])
def test_the_column_row_takes_the_source_of_a_moved_score(tmp_path, moved):
    """The rows of the DIA-NN 1.0.2 scores qvalue follow them to precursor_qvalue and pg_qvalue; a kept score keeps its row."""
    source = tmp_path / "old"
    source.mkdir()
    feature = _lfq_feature(additional_scores=[{"score_name": "qvalue", "score_value": 0.004, "higher_better": False}])
    if not moved:
        feature["precursor_qvalue"] = 0.003
    pg_score = [{"score_name": "qvalue", "score_value": 0.01 if moved else 0.02, "higher_better": False}]
    pg = {**make_pg_record(anchor_protein=PROTEIN), "pg_qvalue": 0.01, "additional_scores": pg_score}
    _write(source / "old.feature.parquet", [feature], extra_metadata={b"qpx_version": b"1.0.2"})
    _write(source / "old.pg.parquet", [pg], extra_metadata={b"qpx_version": b"1.0.2"})
    _write(
        source / "old.ontology.parquet",
        [
            _ontology_row("qvalue", "feature", "PSM-level q-value", "MS:1002354", "Q.Value", "DIA-NN"),
            _ontology_row("qvalue", "pg", "PSM-level q-value", "MS:1002354", "PG.Q.Value", "DIA-NN"),
        ],
    )
    out = tmp_path / "new"
    migrate_dataset(source, out)

    rows = {(entry["field_name"], entry["view"]): entry for entry in pq.read_table(out / "old.ontology.parquet").to_pylist()}
    sources = {key: (row["source_column_name"], row["source_tool"]) for key, row in rows.items()}
    if moved:
        assert ("qvalue", "feature") not in rows
        assert ("qvalue", "pg") not in rows
        assert sources["precursor_qvalue", "feature"] == ("Q.Value", "DIA-NN")
        assert sources["pg_qvalue", "pg"] == ("PG.Q.Value", "DIA-NN")
        assert rows["pg_qvalue", "pg"]["ontology_accession"] == "MS:1002373"
    else:
        assert sources["qvalue", "feature"] == ("Q.Value", "DIA-NN")
        assert sources["qvalue", "pg"] == ("PG.Q.Value", "DIA-NN")
        assert sources["precursor_qvalue", "feature"] == (None, None)
        assert sources["pg_qvalue", "pg"] == (None, None)


@pytest.mark.parametrize("pg_row", ["qvalue", "pg_qvalue"], ids=["converted", "migrated by QPX 1.4.0"])
def test_the_ontology_names_the_column_of_each_spectronaut_qvalue(tmp_path, pg_row):
    """The score qvalue of Spectronaut moves on feature only: PG.Qvalue is the global q-value of a protein group."""
    source = tmp_path / "old"
    source.mkdir()
    footer = {"creator": b"spectronaut", "extra_metadata": {b"qpx_version": b"1.2"}}
    qvalues = {"qvalue": 0.004, "pg_qvalue": 0.001}
    scores = [{"score_name": name, "score_value": value, "higher_better": False} for name, value in qvalues.items()]
    pg = {**make_pg_record(anchor_protein=PROTEIN), "pg_qvalue": 0.01, "global_qvalue": 0.001}
    _write(source / "old.feature.parquet", [_lfq_feature(additional_scores=scores)], **footer)
    _write(source / "old.pg.parquet", [pg], **footer)
    named = (("qvalue", "feature", "EG.Qvalue"), ("pg_qvalue", "feature", "PG.Qvalue"), (pg_row, "pg", "PG.Qvalue"))
    rows = [_ontology_row(field, view, source=name, tool="x") for field, view, name in named]
    _write(source / "old.ontology.parquet", [*rows, _ontology_row("global_qvalue", "pg")])
    migrate_dataset(source, tmp_path / "new")
    rows = pq.read_table(tmp_path / "new" / "old.ontology.parquet").to_pylist()
    sources = {(row["view"], row["field_name"]): row["source_column_name"] for row in rows}
    assert (sources["feature", "precursor_qvalue"], sources["feature", "pg_qvalue"]) == ("EG.Qvalue", "PG.Qvalue")
    assert (sources["pg", "global_qvalue"], sources["pg", "pg_qvalue"]) == ("PG.Qvalue", None)


@pytest.mark.parametrize(
    ("column", "values", "scored", "expected"),
    [
        ("Protein Probability", (0.0013, 0.0), False, [(None, [0.9987]), (None, [1.0])]),
        # QPX before 1.1.2 wrote the probability itself.
        ("Protein Probability", (0.9987, 1.0), False, [(None, [0.9987]), (None, [1.0])]),
        # Development versions before QPX 1.4.0 wrote the score as well.
        ("Protein Probability", (0.0013, 0.0), True, [(None, [0.9987]), (None, [1.0])]),
        ("Protein FDR", (0.0013, 0.0), False, [(0.0013, []), (0.0, [])]),
    ],
)
def test_a_fragpipe_probability_becomes_a_score(tmp_path, column, values, scored, expected):
    """QPX before 1.4.0 wrote it, or 1 minus it, as the pg_qvalue of a report without a column of q-values."""
    source = tmp_path / "old"
    source.mkdir()
    rows = [{**make_pg_record(anchor_protein=name), "pg_qvalue": value} for name, value in zip(("P1", "P2"), values)]
    for row, (_, probabilities) in zip(rows if scored else [], expected):
        row["additional_scores"] = [
            {"score_name": "protein_probability", "score_value": value, "higher_better": True} for value in probabilities
        ]
    _write(source / "old.pg.parquet", rows, creator=b"fragpipe")
    _write(source / "old.ontology.parquet", [_ontology_row("pg_qvalue", "pg", source=column, tool="FragPipe")])
    migrate_dataset(source, tmp_path / "new")
    migrate_dataset(tmp_path / "new", tmp_path / "again")

    for folder in (tmp_path / "new", tmp_path / "again"):
        rows = pq.read_table(folder / "old.pg.parquet").to_pylist()
        assert [(row["pg_qvalue"], [s["score_value"] for s in row["additional_scores"] or []]) for row in rows] == expected
        (named,) = [
            row["field_name"]
            for row in pq.read_table(folder / "old.ontology.parquet").to_pylist()
            if row["source_column_name"] == column
        ]
        assert named == ("pg_qvalue" if column == "Protein FDR" else "protein_probability")


@pytest.mark.parametrize("creator", [b"fragpipe", b"spectronaut"])
@pytest.mark.parametrize(("unique", "kept"), [((0, 0), False), ((0, 2), True)])
def test_unique_peptides_that_a_report_does_not_tell_are_no_count(tmp_path, creator, unique, kept):
    """Older conversions wrote 0 for every group of a report without a column of them; ``peptides`` has the total too."""
    source = tmp_path / "old"
    source.mkdir()
    counts = [{"unique_sequences": count, "total_sequences": 9} for count in unique]
    rows = [{**make_pg_record(anchor_protein=name), "peptide_counts": count} for name, count in zip(("P1", "P2"), counts)]
    _write(source / "old.pg.parquet", rows, creator=creator)
    migrate_dataset(source, tmp_path / "new")

    migrated = pq.read_table(tmp_path / "new" / "old.pg.parquet").to_pylist()
    assert [row["peptide_counts"] for row in migrated] == (counts if kept else [None, None])
    assert [row["peptides"] for row in migrated] == [row["peptides"] for row in rows]


@pytest.mark.parametrize("rewritten", [False, True], ids=["converted", "rewritten"])
def test_a_quantms_pg_coverage_becomes_a_percentage_once(tmp_path, rewritten):
    """The quantms converter of QPX 1.0 wrote the mzTab fraction, 0 for none, as a score too; a migrated file keeps its percentage.

    A value above 1, or without the score as protein-properties fills it in, is a percentage. A rewrite states a newer
    specification.
    """
    source = tmp_path / "old"
    source.mkdir()
    converted = ((PROTEIN, 0.25), ("Q1", 0.0), ("Q4", 45.0))
    rows = [
        {**make_pg_record(anchor_protein=anchor), "sequence_coverage": value, "additional_scores": None}
        for anchor, value in (*converted, ("Q2", None), ("Q3", 45.0), ("sp|Q00402|NUM1_YEAST", 0.5))
    ]
    for row, (_, value) in zip(rows, converted):
        row["additional_scores"] = [{"score_name": "sequence_coverage_percent", "score_value": value, "higher_better": True}]
    _write(source / "old.pg.parquet", rows, creator=b"quantms")
    if rewritten:
        normalize_parquet(source / "old.pg.parquet", source / "old.pg.parquet")
        assert pq.read_metadata(source / "old.pg.parquet").metadata[b"qpx_version"].decode() == QPX_SPEC_VERSION
    migrate_dataset(source, tmp_path / "new")
    migrate_dataset(tmp_path / "new", tmp_path / "again")

    for folder in ("new", "again"):
        migrated = pq.read_table(tmp_path / folder / "old.pg.parquet", columns=["anchor_protein", "sequence_coverage"])
        assert {row["anchor_protein"]: row["sequence_coverage"] for row in migrated.to_pylist()} == {
            PROTEIN: 25.0,
            "Q1": None,
            "Q2": None,
            "Q3": 45.0,
            "Q4": 45.0,
            "Q00402": 0.5,
        }


def test_a_quantms_pg_drops_the_scores_that_repeat_its_columns(tmp_path):
    """QPX 1.0 repeated the float coverage as a double score and the unique peptide count as a score."""
    source = tmp_path / "old"
    source.mkdir()
    scores = [
        {"score_name": "sequence_coverage_percent", "score_value": 0.1, "higher_better": True},
        {"score_name": "peptide_count", "score_value": 3.0, "higher_better": True},
        {"score_name": "other", "score_value": 0.1, "higher_better": True},
    ]
    rows = [
        {**make_pg_record(), "sequence_coverage": 0.1, "peptide_counts": {"unique_sequences": 3, "total_sequences": 4}},
        {**make_pg_record(anchor_protein="Q1"), "sequence_coverage": 45.0, "peptide_counts": None},
    ]
    table = pa.Table.from_pylist([{**row, "additional_scores": scores} for row in rows])
    table = table.set_column(
        table.schema.get_field_index("sequence_coverage"), "sequence_coverage", table["sequence_coverage"].cast(pa.float32())
    )
    pq.write_table(table.replace_schema_metadata({b"qpx_version": b"1.0", b"creator": b"quantms"}), source / "old.pg.parquet")
    migrate_dataset(source, tmp_path / "new")

    migrated = pq.read_table(tmp_path / "new" / "old.pg.parquet", columns=["anchor_protein", "additional_scores"])
    names = {row["anchor_protein"]: [score["score_name"] for score in row["additional_scores"]] for row in migrated.to_pylist()}
    assert names == {PROTEIN: ["other"], "Q1": ["sequence_coverage_percent", "peptide_count", "other"]}


@pytest.mark.parametrize(("group", "second", "kept"), [(PROTEIN, 0.02, 0.02), ("Q00402", None, 0.01)], ids=["group", "no-group"])
def test_rows_that_repeat_an_id_keep_one_copy(tmp_path, group, second, kept):
    """1.0.2 repeated a quantms feature per q-value of its first protein; the copy holding its group's q-value stays.

    Without the group in the pg view, the first copy stays.
    """
    source = tmp_path / "old"
    source.mkdir()
    feature = _lfq_feature(pg_accessions=[{"accession": PROTEIN, "start": None, "end": None}])
    features = [{**feature, "pg_global_qvalue": 0.01}, {**feature, "pg_global_qvalue": second}]
    _write(source / "old.feature.parquet", features, creator=b"quantms-msstats")
    _write(source / "old.pg.parquet", [{**make_pg_record(pg_accessions=[group]), "global_qvalue": 0.02}], creator=b"quantms")
    psm = make_psm_record()
    _write(source / "old.psm.parquet", [psm, {**psm, "posterior_error_probability": 0.5}], creator=b"quantms")
    out = tmp_path / "new"
    written = migrate_dataset(source, out)

    assert (written["feature"], written["psm"]) == (1, 1)
    assert pq.read_table(out / "old.feature.parquet").column("pg_global_qvalue").to_pylist() == [kept]
    assert pq.read_table(out / "old.psm.parquet").column("posterior_error_probability").to_pylist() == [0.001]
    assert pq.read_metadata(out / "old.feature.parquet").metadata[b"identity_source"] == b"derived"


def test_a_feature_holding_a_label_twice_is_dropped_with_its_links(tmp_path):
    """Two features merged into one row cannot be told apart; a PSM of it loses its feature_id."""
    source = tmp_path / "old"
    source.mkdir()
    merged = make_feature_record(intensities=[{"label": "TMT126", "intensity": 1.0}, {"label": "TMT126", "intensity": 2.0}])
    features = [
        {**merged, "sequence": "MERGEDK", "peptidoform": "MERGEDK", "feature_id": 7},
        {**make_feature_record(), "feature_id": 8},
    ]
    _write(source / "old.feature.parquet", features, creator=b"quantms-msstats")
    psm = make_psm_record()
    _write(
        source / "old.psm.parquet",
        [{**psm, "psm_id": 1, "feature_id": 7}, {**psm, "scan": [1002], "psm_id": 2, "feature_id": 8}],
        creator=b"quantms",
    )
    out = tmp_path / "new"
    assert migrate_dataset(source, out)["feature"] == 1

    kept = pq.read_table(out / "old.feature.parquet").to_pylist()
    assert [row["sequence"] for row in kept] == ["PEPTIDEK"]
    assert pq.read_table(out / "old.psm.parquet").column("feature_id").to_pylist() == [None, kept[0]["feature_id"]]


def test_sdrf_characteristics_and_msnet_consensus_support_are_kept(old_dataset, tmp_path):
    """A sample keeps its columns outside the schema; MSNet's consensus_support becomes a score."""
    _write(old_dataset / "old.sample.parquet", [{**make_sample_record(), "treatment": "drug"}])
    feature = pq.read_table(old_dataset / "old.feature.parquet").to_pylist()[0]
    psm = {key: feature[key] for key in ("sequence", "peptidoform", "charge", "is_decoy", "run_file_name", "scan")}
    _write(old_dataset / "old.psm.parquet", [{**psm, "consensus_support": 0.75}], creator=b"msnet")
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    assert pq.read_table(out / "old.sample.parquet").to_pylist()[0]["treatment"] == "drug"
    scores = pq.read_table(out / "old.psm.parquet").to_pylist()[0]["additional_scores"]
    assert scores == [{"score_name": "consensus_support", "score_value": 0.75, "higher_better": None}]


def test_the_cellosaurus_column_becomes_the_cell_line_accession(old_dataset, tmp_path):
    """Only a sample with one cell line keeps its accession: the old column does not pair accessions with names."""
    cell_lines = [
        ("HeLa", "CVCL_0030"),
        (None, "CVCL_0092"),
        ("HeLa; MCF-7", "CVCL_0030"),
        ("A; B", "CVCL_0001; CVCL_0002"),
        ("HeLa", "not available"),
    ]
    rows = [
        {**make_sample_record(f"S{index}"), "cell_line": name, "cellosaurus_accession": accession}
        for index, (name, accession) in enumerate(cell_lines)
    ]
    _write(old_dataset / "old.sample.parquet", rows)
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    table = pq.read_table(out / "old.sample.parquet")
    assert "cellosaurus_accession" not in table.column_names
    assert table.column("cell_line_accession").to_pylist() == ["CVCL_0030", "CVCL_0092", None, None, None]


def test_sdrf_terms_kept_as_given_are_split_into_names_and_accessions(old_dataset, tmp_path):
    """Conversions before specification 1.4 kept NT= and AC= in the values; a migration splits them as a conversion does."""
    terms = [
        ("NT=Homo sapiens;AC=NCBITaxon:9606", "NT=HeLa; AC=CVCL_0030", "CVCL_0030", "NT=anti-CD3;AC=AB:1"),
        ("NT=Homo sapiens;AC=NCBITaxon:9606; NT=Mus musculus;AC=NCBITaxon:10090", "HeLa; NT=HEK293;AC=CVCL_0045", None, "none"),
    ]
    rows = [
        {
            **make_sample_record(f"S{index}"),
            "organism": organism,
            "cell_line": cell_line,
            "cellosaurus_accession": cellosaurus,
            "antibody": antibody,
            "spiked_compound": "SP=Yeast;CT=protein;AC=P00924;QY=10",
            "factor_treatment": "NT=drug;AC=CHEBI:1",
        }
        for index, (organism, cell_line, cellosaurus, antibody) in enumerate(terms)
    ]
    _write(old_dataset / "old.sample.parquet", rows)
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    columns = ["organism", "organism_accession", "cell_line", "cell_line_accession", "antibody", "antibody_accession"]
    table = pq.read_table(out / "old.sample.parquet")
    assert table.select(columns).to_pylist() == [
        dict(zip(columns, ["Homo sapiens", "NCBITaxon:9606", "HeLa", "CVCL_0030", "anti-CD3", "AB:1"])),
        dict(zip(columns, ["Homo sapiens; Mus musculus", "NCBITaxon:9606; NCBITaxon:10090", "HeLa; HEK293", None, "none", None])),
    ]
    # A value without a name stays as it is, beside its accession.
    assert table.column("spiked_compound").to_pylist() == ["SP=Yeast;CT=protein;AC=P00924;QY=10"] * 2
    assert table.column("spiked_compound_accession").to_pylist() == ["P00924"] * 2
    # A factor value is not a term.
    assert table.column("factor_treatment").to_pylist() == ["NT=drug;AC=CHEBI:1"] * 2


def test_old_cells_that_give_the_accession_first_keep_their_pairs(old_dataset, tmp_path):
    """Cells that separate their keys with ';' alone make every '; ' a join, whichever key a cell gives first."""
    rows = [{**make_sample_record("S0"), "cell_line": "NT=HeLa; AC=CVCL_0023;NT=A549; AC=CVCL_0030;NT=HeLa"}]
    _write(old_dataset / "old.sample.parquet", rows)
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    table = pq.read_table(out / "old.sample.parquet")
    assert table.select(["cell_line", "cell_line_accession"]).to_pylist() == [
        {"cell_line": "HeLa; A549", "cell_line_accession": "CVCL_0030; CVCL_0023"}
    ]


def test_a_placeholder_cell_line_accession_takes_the_cellosaurus_column(old_dataset, tmp_path):
    """An SDRF placeholder in an old cell_line_accession column does not hide the Cellosaurus accession."""
    rows = [
        {
            **make_sample_record("S0"),
            "cell_line": "A549",
            "cell_line_accession": "not available",
            "cellosaurus_accession": "CVCL_0023",
        }
    ]
    _write(old_dataset / "old.sample.parquet", rows)
    out = tmp_path / "new"
    migrate_dataset(old_dataset, out)

    assert pq.read_table(out / "old.sample.parquet").column("cell_line_accession").to_pylist() == ["CVCL_0023"]


def test_an_msnet_psm_convert_msnet_never_read_takes_its_columns(tmp_path):
    """The MSNet layout scripts/convert_msnet.py reads, without a footer, becomes what it writes."""
    folder = tmp_path / "msnet"
    folder.mkdir()
    raw = {
        "sequence": "LGMFNIQHCK",
        "modifications": [{"name": "Carbamidomethyl (C)", "positions": [{"position": "9"}]}],
        "precursor_charge": 2,
        "exp_mass_to_charge": 600.3,
        "cal_mass_to_charge": 600.0,
        "peptidoform": "LGMFNIQHC(Carbamidomethyl)K",
        "posterior_error_probability": 0.01,
        "global_qvalue": 0.25,
        "consensus_support": 0.5,
        "retention_time": 1200.5,
        "cv_params": {"Instrument": "Q Exactive", "Collision Energy": None, "isotope_error": 0},
        "reference_file_name": RUN,
        "scan": 4021,
        "is_decoy": False,
    }
    pq.write_table(pa.Table.from_pylist([raw]), folder / "msnet.psm.parquet")
    migrate_dataset(folder, tmp_path / "new")

    row = pq.read_table(tmp_path / "new" / "msnet.psm.parquet").to_pylist()[0]
    assert row["psm_id"] is not None
    assert (row["peptidoform"], row["charge"], row["run_file_name"], row["scan"], row["rt"]) == (
        "LGMFNIQHC[UNIMOD:4]K",
        2,
        RUN,
        [4021],
        1200.5,
    )
    # float32(600.3) is 600.2999878, so the ppm convert_msnet writes is 499.97965, not 500
    assert (row["observed_mz"], row["calculated_mz"], row["mass_error_ppm"]) == pytest.approx((600.3, 600.0, 499.97965494791667))
    assert row["modifications"] == [
        {
            "name": "Carbamidomethyl (C)",
            "accession": "UNIMOD:4",
            "positions": [{"position": 9, "amino_acid": None, "scores": None}],
        }
    ]
    assert row["cv_params"] == [
        {"cv_name": "Instrument", "cv_value": "Q Exactive"},
        {"cv_name": "isotope_error", "cv_value": "0"},
    ]
    assert row["additional_scores"] == [
        {"score_name": "global_qvalue", "score_value": 0.25, "higher_better": None},
        {"score_name": "consensus_support", "score_value": 0.5, "higher_better": None},
    ]


def test_an_msnet_psm_of_writer_1_2_1_dev5_gets_listed_scores_accessions_and_targets(tmp_path):
    """One struct of scores, empty accessions, null is_decoy and cv values, and the dot before an N-terminal tag."""
    folder = tmp_path / "msnet"
    folder.mkdir()
    score = pa.struct([("score_name", pa.string()), ("score_value", pa.float64()), ("higher_better", pa.bool_())])
    position = pa.struct([("position", pa.int32()), ("amino_acid", pa.string()), ("scores", score)])
    modification = pa.struct([("name", pa.string()), ("accession", pa.string()), ("positions", pa.list_(position))])
    schema = pa.schema(
        [
            ("sequence", pa.string()),
            ("peptidoform", pa.string()),
            ("modifications", pa.list_(modification)),
            ("charge", pa.int16()),
            ("is_decoy", pa.bool_()),
            ("run_file_name", pa.string()),
            ("scan", pa.list_(pa.int32())),
            ("cv_params", pa.list_(pa.struct([("cv_name", pa.string()), ("cv_value", pa.string())]))),
            ("consensus_support", pa.float32()),
        ],
        metadata={b"qpx_version": b"1.2", b"creator": b"chengxin", b"writer_version": b"1.2.1.dev5"},
    )
    empty = {"score_name": "", "score_value": None, "higher_better": True}
    flr = {"score_name": "Luciphor_local_flr", "score_value": 0.01, "higher_better": False}
    row = {
        "sequence": "PEPSK",
        "peptidoform": ".[TMTpro]PEPS[Phospho]K",
        "modifications": [
            {"name": "TMTpro", "accession": "", "positions": [{"position": 0, "amino_acid": None, "scores": empty}]},
            {"name": "Phospho", "accession": "", "positions": [{"position": 4, "amino_acid": "S", "scores": flr}]},
        ],
        "charge": 2,
        "is_decoy": None,
        "run_file_name": RUN,
        "scan": [7],
        "cv_params": [{"cv_name": "instrument", "cv_value": "Orbitrap"}, {"cv_name": "isotope error", "cv_value": None}],
        "consensus_support": 1.0,
    }
    pq.write_table(pa.Table.from_pylist([row], schema=schema), folder / "msnet.psm.parquet")
    migrate_dataset(folder, tmp_path / "new")

    row = pq.read_table(tmp_path / "new" / "msnet.psm.parquet").to_pylist()[0]
    assert (row["peptidoform"], row["is_decoy"]) == ("[UNIMOD:2016]-PEPS[UNIMOD:21]K", False)
    assert row["cv_params"] == [{"cv_name": "instrument", "cv_value": "Orbitrap"}]
    assert row["modifications"] == [
        {"name": "TMTpro", "accession": "UNIMOD:2016", "positions": [{"position": 0, "amino_acid": None, "scores": None}]},
        {"name": "Phospho", "accession": "UNIMOD:21", "positions": [{"position": 4, "amino_acid": "S", "scores": [flr]}]},
    ]


@pytest.mark.parametrize(
    ("runs", "names", "expected"),
    [
        (
            ["a_f01", "b_R1_CID", "c_8%_DDA"],
            ["a_f01_consensus_fdr_filter.idXML", "b_R1", "c_8_DDA"],
            ["a_f01", "b_R1_CID", "c_8%_DDA"],
        ),
        (["a_f01"], ["a_f01_consensus_fdr_filter.idXML", "S1"], ["a_f01_consensus_fdr_filter.idXML", "S1"]),
        (["b_R1_CID"], ["b_R1", "b_R1_CID"], ["b_R1", "b_R1_CID"]),
    ],
    ids=["respelled", "a-name-matching-no-run", "a-run-named-already"],
)
def test_run_names_take_the_run_views_spelling_when_each_matches_one_run(tmp_path, runs, names, expected):
    """Old converters wrote an idXML suffix, left out a dissociation suffix or dropped a '%' from a psm run name."""
    folder = tmp_path / "old"
    folder.mkdir()
    samples = [{"sample_accession": "S1", "label": "LFQ"}]
    _write(folder / "old.run.parquet", [{"run_accession": run, "run_file_name": run, "samples": samples} for run in runs])
    _write(folder / "old.psm.parquet", [make_psm_record(run_file_name=name) for name in names])
    migrate_dataset(folder, tmp_path / "new")

    assert pq.read_table(tmp_path / "new" / "old.psm.parquet").column("run_file_name").to_pylist() == expected


def _ontology_row(field, view, name=None, accession=None, source=None, tool=None):
    return {
        "field_name": field,
        "ontology_name": name,
        "ontology_accession": accession,
        "ontology_source": "MS" if accession else None,
        # QPX before 1.1.5 wrote a version without a term too.
        "ontology_version": "4.1.100",
        "view": view,
        "description": "old",
        "source_column_name": source,
        "source_tool": tool,
    }


def test_ontology_rows_take_the_current_terms(old_dataset, tmp_path):
    """The terms QPX defines are those of a new conversion, also where a row had no accession; each row keeps its source."""
    old = [
        _ontology_row("rt", "feature", "scan start time", "MS:1000016", "RT", "DIA-NN"),
        _ontology_row("is_decoy", "pg", "decoy peptide", "MS:1002217", "Reverse", "MaxQuant"),
        _ontology_row("intensity", "pg", "LC-MS feature intensity", "MS:1001840"),
        _ontology_row("lfq", "pg", "label-free quantity"),
        _ontology_row("pg_global_qvalue", "feature", source="Global.PG.Q.Value", tool="DIA-NN"),
        _ontology_row("proteotypic", "feature"),
    ]
    _write(old_dataset / "old.ontology.parquet", old)
    # A DIA-NN group would take the name maxlfq.
    pg = old_dataset / "old.pg.parquet"
    _write(pg, pq.read_table(pg).to_pylist(), creator=b"maxquant")
    feature = old_dataset / "old.feature.parquet"
    (row,) = pq.read_table(feature).to_pylist()
    _write(feature, [{**row, "cv_params": [{"cv_name": "proteotypic", "cv_value": "1"}]}])
    migrate_dataset(old_dataset, tmp_path / "new")

    table = pq.read_table(tmp_path / "new" / "old.ontology.parquet").to_pylist()
    rows = {(row["field_name"], row["view"]): row for row in table}
    rt = rows["rt", "feature"]
    assert (rt["ontology_name"], rt["ontology_accession"], rt["source_column_name"], rt["source_tool"]) == (
        "retention time",
        "MS:1000894",
        "RT",
        "DIA-NN",
    )
    assert rows["is_decoy", "pg"]["ontology_accession"] is None
    assert rows["is_decoy", "pg"]["description"] == "MaxQuant Reverse (no CV term)"
    assert ("intensity", "pg") not in rows
    assert rows["lfq", "pg"]["ontology_name"] == "MaxLFQ intensity"
    global_qvalue = rows["pg_global_qvalue", "feature"]
    assert (global_qvalue["ontology_accession"], global_qvalue["source_column_name"]) == ("MS:1002373", "Global.PG.Q.Value")
    assert rows["proteotypic", "feature"]["ontology_version"] is None


def _migrated_runs(tmp_path, runs, named):
    """The run rows of a migrated dataset with *runs*, each given with its data files, and views with a row per run in *named*."""
    folder = tmp_path / "old"
    folder.mkdir()
    rows = [
        {
            "run_accession": run,
            "run_file_name": run,
            "file_name": files[0],
            "samples": [{"sample_accession": f"S_{name}", "label": "LFQ"} for name in files],
        }
        for run, files in runs.items()
    ]
    _write(folder / "old.run.parquet", rows)
    records = {"feature": make_feature_record, "pg": make_pg_record, "psm": make_psm_record}
    for view, names in named.items():
        _write(folder / f"old.{view}.parquet", [records[view](run_file_name=name) for name in names])
    migrate_dataset(folder, tmp_path / "new")
    return pq.read_table(tmp_path / "new" / "old.run.parquet").to_pylist()


@pytest.mark.parametrize(
    ("runs", "named", "expected"),
    [
        ({"a.d.zip": ["a.d.zip"], "blank.d.zip": ["blank.d.zip"]}, {"feature": ["a"], "psm": ["a"]}, ["a", "blank"]),
        ({"a_1": ["a_1.5ug.raw"], "b": ["b.raw"]}, {"feature": ["a_1.5ug", "b"]}, ["a_1.5ug", "b"]),
        ({"a_1": ["a_1.5ug.raw"]}, {"psm": ["a_1.5ug"]}, ["a_1.5ug"]),
        ({"a.d.zip": ["a.d.zip"]}, {"pg": ["a"]}, ["a"]),
        ({"a_1": ["a_1.5ug.raw", "a_1.7ug.raw"]}, {"feature": ["a_1.5ug", "a_1.7ug"]}, ["a_1"]),
        ({"a.d.zip": ["a.d.zip"]}, {"feature": ["a.d.zip"]}, ["a.d.zip"]),
        ({"a_HCD": ["a.raw"]}, {"feature": ["a_HCD"], "psm": ["a"]}, ["a_HCD"]),
        ({"a_HCD": ["a.raw"]}, {"pg": ["a_HCD"], "psm": ["a"]}, ["a_HCD"]),
        ({"a.d.zip": ["a.d.zip"]}, {}, ["a.d.zip"]),
    ],
    ids=[
        "a-kept-suffix",
        "cut-at-a-dot",
        "psms-only",
        "protein-groups-only",
        "two-files-cut-to-one-run",
        "named-so-by-the-features",
        "split-by-method",
        "split-by-method-without-features",
        "no-view-to-tell",
    ],
)
def test_runs_that_only_run_parquet_names_apart_take_the_names_of_their_files(tmp_path, caplog, runs, named, expected):
    """QPX before 1.4.0 kept some suffixes of a data file in run.parquet, and QPX 1.0 cut its name at the first dot."""
    migrated = _migrated_runs(tmp_path, runs, named)
    assert [(row["run_accession"], row["run_file_name"]) for row in migrated] == [(name, name) for name in expected]
    assert [row["file_name"] for row in migrated] == [files[0] for files in runs.values()]
    assert "not in run.parquet" not in caplog.text


@pytest.mark.parametrize(
    ("files", "named"),
    [
        ({"a.d.zip": "a.d.zip", "a.wiff2": "a.wiff2"}, {"feature": ["a"]}),
        ({"a": "a.raw", "a.wiff2": "a.wiff2"}, {"feature": ["a"]}),
        ({"a.d.zip": "a.d.zip", "a.wiff2": "a.wiff2"}, {"feature": ["a", "a.d.zip"]}),
        ({"a_CID": "a.raw", "a_HCD": "a.raw"}, {"psm": ["a"]}),
    ],
    ids=["two-suffixes", "the-name-of-another-run", "one-named-by-the-features", "split-by-method"],
)
def test_runs_with_data_files_of_one_name_keep_theirs(tmp_path, caplog, files, named):
    """With one name for two runs, a feature would have the samples of both."""
    migrated = _migrated_runs(tmp_path, {run: [name] for run, name in files.items()}, named)
    assert [(row["run_accession"], row["run_file_name"], row["file_name"]) for row in migrated] == [
        (run, run, name) for run, name in files.items()
    ]
    assert "The rows of a can be of several runs" in caplog.text
