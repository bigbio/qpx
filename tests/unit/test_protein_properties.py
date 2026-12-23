"""Fill protein properties from an optional FASTA."""

import gzip

import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.transform import transform
from qpx.transforms.protein_properties import FastaSequences

P12345 = "MPEPTIDEKAAANOTHERKGGG"  # PEPTIDEK at 2-9, ANOTHERK at 12-19
P67890 = "MMTHIRDPEPSSS"  # THIRDPEP at 3-10


def _fasta(tmp_path, text, name="db.fasta"):
    path = tmp_path / name
    path.write_text(text)
    return path


def _dataset_fasta(tmp_path):
    return _fasta(
        tmp_path,
        f">sp|P12345|PROT1_HUMAN Protein one GN=ONE\n{P12345[:10]}\n{P12345[10:]}\n"
        f">sp|P67890|PROT2_HUMAN Protein two GN=TWO\n{P67890}\n"
        f">DECOY_sp|P12345|PROT1_HUMAN\n{P12345[::-1]}\n",
    )


class TestFastaSequences:
    def test_reachable_by_full_identifier_and_by_accession(self, tmp_path):
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">sp|P12345|NAME desc\nMPEP\nTIDE*\n"))
        assert fasta.get("sp|P12345|NAME") == "MPEPTIDE"
        assert fasta.get("P12345") == "MPEPTIDE"

    def test_bare_identifier_header(self, tmp_path):
        assert FastaSequences.from_path(_fasta(tmp_path, ">P12345\nMPEP\n")).get("P12345") == "MPEP"

    @pytest.mark.parametrize(
        ("header", "bare"),
        [
            ("CONTAM_sp|P05787|K2C8_HUMAN", "CONTAM_P05787"),
            ("CONTAM_sp|CONTAM_P02768|ALBU_HUMAN", "CONTAM_P02768"),
            ("contam_sp|P60712|ACTB_BOVIN", "contam_P60712"),  # FragPipe's marker
            ("contam_sp|CUSTOM1|NAME", "contam_CUSTOM1"),  # a custom contaminant id FragPipe writes with its marker
            ("contam_ref|CUSTOM1|NAME", "contam_CUSTOM1"),  # of any database
        ],
    )
    def test_contaminant_reachable_by_the_bare_accession_converters_write(self, tmp_path, header, bare):
        """Converters keep the contaminant marker on the bare accession; the FASTA must resolve it."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, f">{header}\nMPEP\n"))
        assert fasta.get(bare) == "MPEP"
        assert fasta.canonical_accession(header) == fasta.canonical_accession(bare) == bare

    def test_a_database_name_with_an_underscore_is_not_a_marker(self, tmp_path):
        """Only a decoy, contaminant or entrapment marker stays on an id; ``custom_`` names the database."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">custom_sp|CUSTOM1|NAME\nMPEP\n"))
        assert fasta.get("CUSTOM1") == "MPEP"

    def test_a_custom_contaminant_is_not_found_by_its_unmarked_id(self, tmp_path):
        """The unmarked id of a custom contaminant is another protein: it does not resolve to the contaminant."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">contam_sp|CUSTOM1|NAME\nMPEP\n"))
        assert fasta.get("CUSTOM1") is None

    def test_a_contaminant_does_not_erase_its_target(self, tmp_path):
        """A contaminant copy with another sequence shares the target's accession field."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">sp|P05787|K2C8_HUMAN\nMPEP\n>CONTAM_sp|P05787|K2C8_HUMAN\nMKKK\n"))
        assert fasta.get("P05787") == "MPEP"
        assert fasta.get("CONTAM_P05787") == "MKKK"
        # A header the FASTA does not hold, as one with an older entry name, falls back to its own accession
        assert fasta.get("CONTAM_sp|P05787|OLD_ENTRY") == fasta.entry("CONTAM_sp|P05787|OLD_ENTRY")[1] == "MKKK"
        assert fasta.get("sp|P05787|OLD_ENTRY") == "MPEP"

    def test_a_contaminant_missing_from_the_fasta_does_not_take_its_targets_key(self, tmp_path):
        """Without its own entry a contaminant resolves to nothing, not to its target's sequence."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">sp|P05787|K2C8_HUMAN\nMPEP\n"))
        assert fasta.get("CONTAM_sp|P05787|K2C8_HUMAN") is None
        assert fasta.canonical_accession("CONTAM_sp|P05787|K2C8_HUMAN") == "CONTAM_sp|P05787|K2C8_HUMAN"

    def test_decoy_entries_do_not_erase_the_target(self, tmp_path):
        """DECOY_sp|P12345|.. shares the accession field with the target; indexing it
        would turn P12345 into a conflict and lose the real sequence."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">sp|P12345|N\nMPEPTIDE\n>DECOY_sp|P12345|N\nEDITPEPM\n"))
        assert fasta.get("P12345") == "MPEPTIDE"
        assert fasta.decoy_entries == 1

    @pytest.mark.parametrize(
        ("target", "decoy"),
        [
            ("tr|A9ET61|A9ET61_SORC5", "tr|A9ET61|A9ET61_SORC5_rev"),  # quantms decoy_string_position suffix
            ("sp|A9F596|ACCA_SORC5", "revsp|A9F596|ACCA_SORC5"),  # decoy_string "rev" without a separator
        ],
    )
    def test_the_decoy_affix_of_the_database_is_found(self, tmp_path, target, decoy):
        """A suffix or an unseparated prefix that half the entries carry marks the decoys, as OpenMS reads them."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, f">{target}\nMPEPTIDE\n>{decoy}\nEDITPEPM\n"))
        assert fasta.get(target.split("|")[1]) == "MPEPTIDE"
        assert fasta.decoy_entries == 1
        assert fasta.get(decoy) is None

    def test_an_affix_few_entries_carry_marks_no_decoy(self, tmp_path):
        fasta = FastaSequences.from_path(
            _fasta(tmp_path, ">DECR1_HUMAN\nMKK\n>sp|P12345|A_HUMAN\nMPEP\n>sp|P67890|B_HUMAN\nMTTT\n")
        )
        assert fasta.get("DECR1_HUMAN") == "MKK"
        assert fasta.decoy_entries == 0

    def test_a_decoy_identifier_does_not_resolve_to_its_target(self, tmp_path):
        """The accession field of DECOY_sp|ALDOA_RABIT| names the target, whose sequence is not the decoy's."""
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">sp|ALDOA_RABIT|\nMPHS\n>DECOY_sp|ALDOA_RABIT|\nMHLP\n"))
        assert fasta.get("sp|ALDOA_RABIT|") == "MPHS"
        assert fasta.get("DECOY_sp|ALDOA_RABIT|") is None

    def test_conflicting_sequences_resolve_to_nothing(self, tmp_path):
        fasta = FastaSequences.from_path(_fasta(tmp_path, ">sp|P12345|A\nMPEP\n>tr|P12345|B\nMKKK\n"))
        assert fasta.get("P12345") is None
        assert fasta.get("sp|P12345|A") == "MPEP"

    def test_absent_protein_is_none(self, tmp_path):
        assert FastaSequences.from_path(_fasta(tmp_path, ">sp|P12345|A\nMPEP\n")).get("Q99999") is None

    def test_gzip(self, tmp_path):
        path = tmp_path / "db.fasta.gz"
        with gzip.open(path, "wt") as handle:
            handle.write(">sp|P12345|A\nMPEP\n")
        assert FastaSequences.from_path(path).get("P12345") == "MPEP"


def _run(dataset_dir, fasta, *extra):
    result = CliRunner().invoke(transform, ["protein-properties", "--dataset", str(dataset_dir), "--fasta", str(fasta), *extra])
    assert result.exit_code == 0, result.output
    return result


def _rows(dataset_dir, view):
    return pq.read_table(dataset_dir / f"exp.{view}.parquet").to_pylist()


def test_fills_pg_properties_and_feature_positions(dataset_dir, tmp_path):
    before_ids = [r["feature_id"] for r in _rows(dataset_dir, "feature")]
    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")

    pg = {r["anchor_protein"]: r for r in _rows(dataset_dir, "pg")}
    # P12345: PEPTIDEK (2-9) + ANOTHERK (12-19) = 16 of 22 residues
    assert pg["P12345"]["sequence_coverage"] == pytest.approx(100 * 16 / 22, rel=1e-5)
    assert pg["P12345"]["molecular_weight"] > 0
    # THIRDPEP is grouped to P12345, not P67890: no peptide maps to P67890, so no
    # coverage is invented, but its mass is still known from the FASTA.
    assert pg["P67890"]["sequence_coverage"] is None
    assert pg["P67890"]["molecular_weight"] > 0

    features = {r["sequence"]: r for r in _rows(dataset_dir, "feature")}
    assert features["PEPTIDEK"]["pg_positions"] == [{"protein_accession": "P12345", "start": 2, "end": 9}]
    assert features["ANOTHERK"]["pg_positions"] == [{"protein_accession": "P12345", "start": 12, "end": 19}]
    # Its group's protein does not contain it: no position from another protein.
    assert features["THIRDPEP"]["pg_positions"] is None
    assert [r["feature_id"] for r in _rows(dataset_dir, "feature")] == before_ids


def test_fills_a_contaminant_written_with_its_marker(dataset_dir, tmp_path):
    """Positions and coverage reach CONTAM_P05787, and its target keeps its own sequence."""
    from qpx.writers import FeatureWriter, PgWriter
    from tests.conftest import make_feature_record, make_pg_record

    contaminant = "CONTAM_P05787"
    feature = make_feature_record(sequence="PEPTIDEK", anchor_protein=contaminant)
    feature["pg_accessions"] = [{"accession": contaminant, "start": None, "end": None}]
    with FeatureWriter(dataset_dir / "exp.feature.parquet") as writer:
        writer.write_batch([feature])
    with PgWriter(dataset_dir / "exp.pg.parquet") as writer:
        writer.write_batch([make_pg_record(anchor_protein=anchor, pg_accessions=[anchor]) for anchor in (contaminant, "P05787")])
    fasta = _fasta(tmp_path, f">sp|P05787|K2C8_HUMAN\n{P67890}\n>CONTAM_sp|P05787|K2C8_HUMAN\n{P12345}\n")

    _run(dataset_dir, fasta, "--in-place")

    assert _rows(dataset_dir, "feature")[0]["pg_positions"] == [{"protein_accession": contaminant, "start": 2, "end": 9}]
    pg = {row["anchor_protein"]: row for row in _rows(dataset_dir, "pg")}
    assert pg[contaminant]["sequence_coverage"] == pytest.approx(100 * 8 / 22, rel=1e-5)
    assert pg["P05787"]["molecular_weight"] > 0


def test_keeps_the_qpx_footer_identity(dataset_dir, tmp_path):
    before = pq.ParquetFile(dataset_dir / "exp.feature.parquet").schema_arrow.metadata
    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")
    after = pq.ParquetFile(dataset_dir / "exp.feature.parquet").schema_arrow.metadata
    for key in (b"identity_composite", b"primary_key", b"file_type", b"qpx_version"):
        assert after.get(key) == before.get(key), key
    assert after[b"uuid"] != before[b"uuid"]


def test_the_result_still_validates(dataset_dir, tmp_path):
    from qpx.cli.validate import validate_cmd

    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")
    result = CliRunner().invoke(validate_cmd, ["--dataset", str(dataset_dir)])

    assert "INVALID" not in result.output, result.output
    assert "Overall: VALID" in result.output, result.output


def test_never_overwrites_a_recorded_value(dataset_dir, tmp_path):
    from qpx.writers import PgWriter
    from tests.conftest import make_pg_record

    record = make_pg_record(anchor_protein="P12345", run_file_name="run_01")
    record["sequence_coverage"] = 12.5
    record["molecular_weight"] = 99.0
    with PgWriter(dataset_dir / "exp.pg.parquet") as writer:
        writer.write_batch([record])

    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")

    row = _rows(dataset_dir, "pg")[0]
    assert row["sequence_coverage"] == pytest.approx(12.5)
    assert row["molecular_weight"] == pytest.approx(99.0)


def test_proteins_missing_from_the_fasta_stay_null_and_are_reported(dataset_dir, tmp_path):
    """A DIA-NN internal decoy or a protein from another database is not in the FASTA."""
    fasta = _fasta(tmp_path, f">sp|P67890|PROT2_HUMAN\n{P67890}\n")
    result = _run(dataset_dir, fasta, "--in-place")

    pg = {r["anchor_protein"]: r for r in _rows(dataset_dir, "pg")}
    assert pg["P12345"]["sequence_coverage"] is None
    assert pg["P12345"]["molecular_weight"] is None
    assert all(r["pg_positions"] is None for r in _rows(dataset_dir, "feature"))
    assert "anchors not in the FASTA" in result.output
    assert "P12345" in result.output


def test_decoy_rows_are_not_annotated(dataset_dir, tmp_path):
    from qpx.writers import PgWriter
    from tests.conftest import make_pg_record

    with PgWriter(dataset_dir / "exp.pg.parquet") as writer:
        writer.write_batch([make_pg_record(anchor_protein="P12345", run_file_name="run_01", is_decoy=True)])

    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")

    row = _rows(dataset_dir, "pg")[0]
    assert row["sequence_coverage"] is None
    assert row["molecular_weight"] is None


def test_records_a_provenance_step_with_the_fasta_checksum(dataset_dir, tmp_path):
    import hashlib

    fasta = _dataset_fasta(tmp_path)
    _run(dataset_dir, fasta, "--in-place")

    steps = pq.read_table(dataset_dir / "exp.provenance.parquet").to_pylist()
    step = steps[-1]
    assert step["step_name"] == "protein_properties_from_fasta"
    assert step["step_order"] == len(steps)
    params = {p["key"]: p["value"] for p in step["parameters"]}
    assert params["fasta_sha256"] == hashlib.sha256(fasta.read_bytes()).hexdigest()
    assert params["feature_pg_positions_filled"] == "2"


def test_output_folder_leaves_the_source_untouched(dataset_dir, tmp_path):
    before = (dataset_dir / "exp.pg.parquet").read_bytes()
    out = tmp_path / "annotated"
    _run(dataset_dir, _dataset_fasta(tmp_path), "--output-folder", str(out))

    assert (dataset_dir / "exp.pg.parquet").read_bytes() == before
    assert pq.read_table(out / "exp.pg.parquet").to_pylist()[0]["molecular_weight"] is not None


@pytest.mark.parametrize("args", [[], ["--in-place", "--output-folder", "x"]])
def test_requires_exactly_one_destination(dataset_dir, tmp_path, args):
    result = CliRunner().invoke(
        transform,
        ["protein-properties", "--dataset", str(dataset_dir), "--fasta", str(_dataset_fasta(tmp_path)), *args],
    )
    assert result.exit_code != 0


def test_coverage_counts_shared_peptides_named_by_psm_evidence(dataset_dir, tmp_path):
    """Group membership alone drops peptides shared across groups. On PXD000612
    that put ACTB at 4.5% coverage against OpenMS's 84.3%. A PSM whose evidence
    names the anchor must count toward its coverage."""
    from qpx.writers import PsmWriter
    from tests.conftest import make_psm_record

    # THIRDPEP is grouped to P12345 in the feature view, but its PSM evidence
    # also names P67890, whose sequence contains it (3-10 of 13).
    psm = make_psm_record(sequence="THIRDPEP", run_file_name="run_02")
    psm["protein_accessions"] = ["P12345", "P67890"]
    with PsmWriter(dataset_dir / "exp.psm.parquet") as writer:
        writer.write_batch([psm])

    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")

    pg = {r["anchor_protein"]: r for r in _rows(dataset_dir, "pg")}
    assert pg["P67890"]["sequence_coverage"] == pytest.approx(100 * 8 / 13, rel=1e-5)
    features = {r["sequence"]: r for r in _rows(dataset_dir, "feature")}
    # Positions stay tied to the feature's own group (P12345), not the PSM evidence.
    assert features["THIRDPEP"]["pg_positions"] is None


def test_coverage_keeps_psm_evidence_after_accession_normalization(dataset_dir, tmp_path):
    """Normalizing identifiers, the PSM view's included, must retain shared-peptide PSM evidence."""
    from qpx.transforms.accession_normalizer import _normalization_footer, _normalize_table
    from qpx.transforms.protein_properties import _rewrite_view
    from qpx.writers import PsmWriter
    from tests.conftest import make_psm_record

    fasta = _dataset_fasta(tmp_path)
    full = "sp|P67890|PROT2_HUMAN"
    # Give the fixture the full identifiers of an earlier qpx.
    full_ids = {"P12345": "sp|P12345|PROT1_HUMAN", "P67890": full}
    for view in ("feature", "pg"):
        path = dataset_dir / f"exp.{view}.parquet"
        staging = path.with_name(f"full.{view}.parquet")
        _rewrite_view(path, staging, lambda table: _normalize_table(table, full_ids), _normalization_footer(pq.ParquetFile(path)))
        staging.replace(path)
    psm = make_psm_record(sequence="THIRDPEP", run_file_name="run_02")
    psm["protein_accessions"] = [full]
    with PsmWriter(dataset_dir / "exp.psm.parquet") as writer:
        writer.write_batch([psm])

    result = CliRunner().invoke(transform, ["normalize-accessions", "--dataset", str(dataset_dir), "--in-place"])
    assert result.exit_code == 0, result.output
    anchors_before = [row["anchor_protein"] for row in _rows(dataset_dir, "pg")]
    _run(dataset_dir, fasta, "--in-place")

    pg = {row["anchor_protein"]: row for row in _rows(dataset_dir, "pg")}
    anchor = "P67890"
    assert pg[anchor]["sequence_coverage"] == pytest.approx(100 * 8 / 13, rel=1e-5)
    assert list(pg) == anchors_before
    assert [row["protein_accessions"] for row in _rows(dataset_dir, "psm")] == [[anchor]]


def test_normalize_accessions_accepts_a_psm_only_dataset(tmp_path):
    from qpx.writers import PsmWriter
    from tests.conftest import make_psm_record

    record = make_psm_record()
    record["protein_accessions"] = ["sp|P12345|PROT1_HUMAN"]
    with PsmWriter(tmp_path / "exp.psm.parquet") as writer:
        writer.write_batch([record])

    result = CliRunner().invoke(transform, ["normalize-accessions", "--dataset", str(tmp_path), "--in-place"])

    assert result.exit_code == 0, result.output
    assert [row["protein_accessions"] for row in _rows(tmp_path, "psm")] == [["P12345"]]


def test_normalize_accessions_copies_a_partitioned_mz_view(tmp_path):
    import pyarrow as pa

    from qpx.dataset import Dataset
    from qpx.writers import FeatureWriter, MzWriter
    from tests.conftest import make_feature_record
    from tests.unit.test_cross_view_validation import _mz_record

    source = tmp_path / "source"
    source.mkdir()
    feature = make_feature_record(anchor_protein="sp|P12345|PROT1_HUMAN")
    feature["pg_accessions"][0]["accession"] = feature["anchor_protein"]
    with FeatureWriter(source / "exp.feature.parquet") as writer:
        writer.write_batch([feature])
    spectra = pa.Table.from_pylist([_mz_record(42, "run_01")], schema=MzWriter.view_schema().get_arrow_schema())
    MzWriter.write_partitioned(spectra, source / "mz")

    output = tmp_path / "normalized"
    result = CliRunner().invoke(transform, ["normalize-accessions", "--dataset", str(source), "--output-folder", str(output)])

    assert result.exit_code == 0, result.output
    assert _rows(output, "feature")[0]["anchor_protein"] == "P12345"
    with Dataset(output) as dataset:
        assert "mz" in dataset.available_structures
        assert dataset.mz.select("id", "run_file_name").to_arrow().to_pylist() == [
            {"id": "spectrum_42", "run_file_name": "run_01"}
        ]
    for part in (source / "mz").rglob("*.parquet"):
        assert (output / part.relative_to(source)).read_bytes() == part.read_bytes()


def test_normalize_accessions_handles_hive_feature_parts(tmp_path):
    import pyarrow as pa

    from qpx.dataset import Dataset
    from qpx.writers import FeatureWriter, PsmWriter
    from tests.conftest import make_feature_record, make_psm_record

    source = tmp_path / "source"
    records = [make_feature_record(run_file_name=run, anchor_protein="sp|P12345|PROT1_HUMAN") for run in ("run_01", "run_02")]
    for record in records:
        record["pg_accessions"][0]["accession"] = record["anchor_protein"]
    table = pa.Table.from_pylist(records, schema=FeatureWriter(source / "unused").record_schema)
    FeatureWriter.write_partitioned(table, source / "feature")
    # The flat views of the dataset name its file prefix.
    with PsmWriter(source / "exp.psm.parquet") as writer:
        writer.write_batch([make_psm_record()])

    output = tmp_path / "normalized"
    result = CliRunner().invoke(transform, ["normalize-accessions", "--dataset", str(source), "--output-folder", str(output)])

    assert result.exit_code == 0, result.output
    parts = {part.relative_to(source) for part in source.rglob("*.parquet")}
    assert len(parts) == 3
    assert {part.relative_to(output) for part in output.rglob("*.parquet")} == parts
    with Dataset(output) as dataset:
        rows = dataset.feature.select("run_file_name", "anchor_protein").to_arrow().to_pylist()
        assert {row["run_file_name"]: row["anchor_protein"] for row in rows} == {"run_01": "P12345", "run_02": "P12345"}


@pytest.mark.parametrize("in_place", [True, False])
def test_new_provenance_updates_structure_count(dataset_dir, tmp_path, in_place):
    """The final count includes new provenance and protein views once and excludes staging files."""
    from qpx import Dataset
    from qpx.writers import DatasetWriter

    with Dataset(dataset_dir) as dataset:
        record = dataset.dataset_meta.to_df().iloc[0].to_dict()
        record.update(dataset.compute_integrity())
    with DatasetWriter(dataset_dir / "exp.dataset.parquet") as writer:
        writer.write_batch([record])
    source_before = (dataset_dir / "exp.dataset.parquet").read_bytes()
    assert record["total_structures"] == 5
    output = dataset_dir if in_place else tmp_path / "annotated"
    destination = ["--in-place"] if in_place else ["--output-folder", str(output)]
    _run(dataset_dir, _dataset_fasta(tmp_path), *destination)

    with Dataset(output) as dataset:
        metadata = dataset.dataset_meta.to_df().iloc[0]
        assert metadata["total_structures"] == dataset.compute_integrity()["total_structures"] == 7
        assert dataset.verify_integrity() == {"errors": [], "warnings": []}
    if not in_place:
        assert (dataset_dir / "exp.dataset.parquet").read_bytes() == source_before

    _run(output, _dataset_fasta(tmp_path), "--in-place")
    assert _rows(output, "dataset")[0]["total_structures"] == 7


@pytest.mark.parametrize("in_place", [True, False])
def test_the_protein_view_gets_its_ontology_rows(dataset_dir, tmp_path, in_place):
    """The protein view written after the conversion is described in the ontology view, which the integrity record covers."""
    from qpx import Dataset
    from qpx.writers import DatasetWriter
    from qpx.writers.ontology import OntologyWriter

    kept = {"field_name": "anchor_protein", "view": "pg", "ontology_name": "anchor protein", "ontology_accession": "MS:1001591"}
    with OntologyWriter(dataset_dir / "exp.ontology.parquet", creator="qpx") as writer:
        writer.write_batch([kept])
    with Dataset(dataset_dir) as dataset:
        record = dataset.dataset_meta.to_df().iloc[0].to_dict()
        record.update(dataset.compute_integrity())
    with DatasetWriter(dataset_dir / "exp.dataset.parquet") as writer:
        writer.write_batch([record])
    source_ontology = (dataset_dir / "exp.ontology.parquet").read_bytes()
    output = dataset_dir if in_place else tmp_path / "annotated"
    _run(dataset_dir, _dataset_fasta(tmp_path), *(["--in-place"] if in_place else ["--output-folder", str(output)]))

    terms = {(row["view"], row["field_name"]): row["ontology_accession"] for row in _rows(output, "ontology")}
    assert terms[("pg", "anchor_protein")] == "MS:1001591"
    assert terms[("protein", "gene_name")] == "MS:1000934"
    assert {view for view, _ in terms} == {"pg", "protein"}
    with Dataset(output) as dataset:
        assert dataset.verify_integrity() == {"errors": [], "warnings": []}
    if not in_place:
        assert (dataset_dir / "exp.ontology.parquet").read_bytes() == source_ontology


def test_coverage_does_not_merge_conflicting_fasta_accessions(dataset_dir, tmp_path):
    """Different sequences sharing a bare accession keep their own protein evidence."""
    from qpx.writers import PgWriter, PsmWriter
    from tests.conftest import make_pg_record, make_psm_record

    fasta = _fasta(tmp_path, ">sp|P12345|A\nMPEPTIDEK\n>tr|P12345|B\nMPEPTIDEKAAA\n")
    anchors = ["sp|P12345|A", "tr|P12345|B", "P12345"]
    with PgWriter(dataset_dir / "exp.pg.parquet") as writer:
        writer.write_batch([make_pg_record(anchor_protein=anchor, pg_accessions=[anchor]) for anchor in anchors])
    (dataset_dir / "exp.feature.parquet").unlink()
    psm = make_psm_record()
    psm["protein_accessions"] = [anchors[0]]
    with PsmWriter(dataset_dir / "exp.psm.parquet") as writer:
        writer.write_batch([psm])

    _run(dataset_dir, fasta, "--in-place")

    pg = {row["anchor_protein"]: row for row in _rows(dataset_dir, "pg")}
    assert pg[anchors[0]]["sequence_coverage"] == pytest.approx(100 * 8 / 9, rel=1e-5)
    assert pg[anchors[1]]["sequence_coverage"] is None
    assert pg["P12345"]["sequence_coverage"] is None
    assert pg["P12345"]["molecular_weight"] is None


def test_coverage_does_not_alias_decoy_evidence_to_a_target(dataset_dir, tmp_path):
    """A target PSM can name decoy proteins; their identifiers must stay distinct."""
    from qpx.writers import PsmWriter
    from tests.conftest import make_psm_record

    psm = make_psm_record(sequence="THIRDPEP", run_file_name="run_02")
    psm["protein_accessions"] = ["DECOY_sp|P67890|PROT2_HUMAN"]
    with PsmWriter(dataset_dir / "exp.psm.parquet") as writer:
        writer.write_batch([psm])

    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")

    pg = {row["anchor_protein"]: row for row in _rows(dataset_dir, "pg")}
    assert pg["P67890"]["sequence_coverage"] is None


def test_rewrite_keeps_the_qpx_parquet_encoding(dataset_dir, tmp_path):
    """Rewritten views must be encoded like every other QPX writer, not with pyarrow
    defaults (byte-stream-split on rt/mz, zstd level, dictionaries, format 2.6)."""

    def encodings(path):
        meta = pq.ParquetFile(path).metadata
        out = {}
        for rg in range(meta.num_row_groups):
            for col in range(meta.num_columns):
                chunk = meta.row_group(rg).column(col)
                out[chunk.path_in_schema] = (tuple(sorted(chunk.encodings)), chunk.compression)
        return out, meta.format_version

    before, before_version = encodings(dataset_dir / "exp.feature.parquet")
    _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")
    after, after_version = encodings(dataset_dir / "exp.feature.parquet")

    assert after_version == before_version
    for column in ("rt", "calculated_mz", "observed_mz"):
        if column in before:
            assert after[column] == before[column], column


def test_coverage_uses_a_partitioned_psm_view(dataset_dir, tmp_path):
    """Dataset reads a PSM view split into psm/; skipping it silently fell back to
    group membership for coverage (the ACTB 4.5% vs 84.3% undercount)."""
    from qpx.writers import PsmWriter
    from tests.conftest import make_psm_record

    psm = make_psm_record(sequence="THIRDPEP", run_file_name="run_02")
    psm["protein_accessions"] = ["P12345", "P67890"]
    part = dataset_dir / "psm" / "run_file_name=run_02"
    part.mkdir(parents=True)
    with PsmWriter(part / "part-0.parquet") as writer:
        writer.write_batch([psm])

    result = _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")

    pg = {r["anchor_protein"]: r for r in _rows(dataset_dir, "pg")}
    assert pg["P67890"]["sequence_coverage"] == pytest.approx(100 * 8 / 13, rel=1e-5)
    assert "coverage evidence from: feature, psm" in result.output


def test_reports_when_no_psm_evidence_is_available(dataset_dir, tmp_path):
    result = _run(dataset_dir, _dataset_fasta(tmp_path), "--in-place")

    assert "coverage evidence from: feature" in result.output
    assert "no PSM view" in result.output


def test_rewrite_never_reads_a_whole_row_group(dataset_dir, tmp_path, monkeypatch):
    """A TMT pg view over ~1,000 runs has row groups whose nested intensity lists
    exceed 2 GB; pyarrow cannot read such a group in one call (PXD023662). The
    rewrite must stream bounded batches and give the same result."""
    import pyarrow as pa

    from qpx.transforms import protein_properties

    reference = tmp_path / "reference"
    reference.mkdir()
    for path in dataset_dir.iterdir():
        if path.is_file():
            (reference / path.name).write_bytes(path.read_bytes())
    fasta = _dataset_fasta(tmp_path)
    _run(reference, fasta, "--in-place")

    def too_large(self, *args, **kwargs):
        raise pa.ArrowNotImplementedError("Nested data conversions not implemented for chunked array outputs")

    monkeypatch.setattr(pq.ParquetFile, "read_row_group", too_large)
    monkeypatch.setattr(protein_properties, "_REWRITE_BATCH_BYTES", 1)
    _run(dataset_dir, fasta, "--in-place")

    for view in ("pg", "feature"):
        assert _rows(dataset_dir, view) == _rows(reference, view), view


def test_rewrite_batches_are_sized_by_decoded_bytes(tmp_path, monkeypatch):
    """Dictionary-encoded nested columns (``grouped_runs``) decode ~50x larger than
    the footer's encoded size; a batch sized from the footer still overflowed on
    PXD023662. Batches must be bounded by their decoded size."""
    import pyarrow as pa

    from qpx.transforms import protein_properties

    runs = [f"run_{i:04d}_a_long_tmt_raw_file_name" for i in range(200)]
    table = pa.table({"grouped_runs": [runs] * 2000})
    path = tmp_path / "nested.parquet"
    pq.write_table(table, path, row_group_size=2000, use_dictionary=True)
    parquet = pq.ParquetFile(path)
    bound = 1_000_000
    assert parquet.metadata.row_group(0).total_byte_size < bound < table.nbytes

    monkeypatch.setattr(protein_properties, "_REWRITE_BATCH_BYTES", bound)
    batch_size = protein_properties._rewrite_batch_rows(parquet, 0)
    batch = next(parquet.iter_batches(batch_size=batch_size, row_groups=[0]))
    assert 1 <= batch.num_rows < 2000
    assert batch.nbytes <= 2 * bound
