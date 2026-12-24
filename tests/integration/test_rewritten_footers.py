"""A dataset that is written again keeps what the footers of its views say of the rows, and its provenance."""

import json

import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

import qpx
from qpx.cli.main import qpx_main
from qpx.writers import FeatureWriter, MzWriter, OntologyWriter, PgWriter, PsmWriter, XicWriter
from qpx.writers.provenance import append_provenance_step
from qpx.writers.xic import XicExtraction
from tests.conftest import make_feature_record, make_pg_record, make_psm_record, make_xic_record

SAID = {
    "feature": {b"creator": b"tool", b"scan_format": b"index"},
    "psm": {b"creator": b"tool", b"scan_format": b"index", b"spectrum_content": b"matched_peaks"},
    "pg": {b"creator": b"tool"},
    "xic": {b"creator": b"tool", b"xic_selection": b"targets", b"xic_window": b"full"},
    "mz": {b"creator": b"tool", b"spectrum_content": b"selected_ms_levels"},
}
ACQUIRED = "2024-01-02 03:04:05"


def _dataset(folder, run, acquired=ACQUIRED, spectra=b"selected_ms_levels"):
    folder.mkdir()
    with FeatureWriter(folder / "exp.feature.parquet", creator="tool", scan_format="index") as writer:
        writer.write_batch([make_feature_record(run_file_name=run)])
    with PsmWriter(folder / "exp.psm.parquet", creator="tool", scan_format="index") as writer:
        writer.add_footer_metadata({b"spectrum_content": b"matched_peaks"})
        writer.write_batch([make_psm_record(run_file_name=run)])
    with PgWriter(folder / "exp.pg.parquet", creator="tool") as writer:
        writer.write_batch([make_pg_record(run_file_name=run)])
    feature_id = pq.read_table(folder / "exp.feature.parquet")["feature_id"][0].as_py()
    extraction = XicExtraction(selection="targets", window="full")
    with XicWriter(folder / "exp.xic.parquet", creator="tool", extraction=extraction) as writer:
        writer.write_batch([{**make_xic_record(feature_id, run_file_name=run), "xic_id": run}])
    spectrum = {
        "id": run,
        "run_file_name": run,
        "ms_level": 2,
        "centroid": True,
        "scan_start_time": 1.0,
        "total_ion_current": 2.0,
    }
    with MzWriter(folder / "exp.mz.parquet", creator="tool") as writer:
        writer.add_footer_metadata({b"spectrum_content": spectra, b"acquisition_start": json.dumps({run: acquired}).encode()})
        writer.write_batch([{**spectrum, "mz": [100.0], "intensity": [2.0]}])
    step = {"step_category": "conversion", "step_name": "convert", "tool_name": "tool"}
    provenance = folder / "exp.provenance.parquet"
    append_provenance_step(provenance, provenance, step)
    return folder


def _command(*command):
    def rewrite(source, output):
        arguments = [*command, "--dataset", str(source), "--output-folder", str(output)]
        if command[-1] in ("gene-map", "protein-properties"):
            fasta = source.parent / "proteins.fasta"
            fasta.write_text(">sp|P12345|TEST_HUMAN Test GN=GENE1\nMPEPTIDEK\n")
            arguments += ["--fasta", str(fasta)]
        result = CliRunner().invoke(qpx_main, arguments, catch_exceptions=False)
        assert result.exit_code == 0, result.output
        return output

    return pytest.param(rewrite, id=command[-1])


def _save_structure(source, _output):
    with qpx.open_dataset(str(source)) as dataset:
        for view in SAID:
            dataset.save_structure(getattr(dataset, view).to_arrow(), view)
    return source


def _merged(output, *sources, **options):
    with qpx.DatasetCollection([qpx.open_dataset(str(folder)) for folder in sources]) as collection:
        collection.merge(output, **options)
    return output


def _merge(source, output, **options):
    return _merged(output, source, _dataset(source.parent / "other", "run_b"), **options)


def _namespaced_merge(source, output):
    return _merge(source, output, on_collision="namespace")


@pytest.mark.parametrize(
    "rewrite",
    [
        _command("migrate"),
        *(_command("transform", name) for name in ("gene-map", "normalize-accessions", "protein-properties", "relayout")),
        _save_structure,
        _merge,
        _namespaced_merge,
    ],
)
def test_a_view_written_again_keeps_what_its_footer_says_of_the_rows(tmp_path, rewrite):
    """The tool they come from, how their scans are given, what their spectra and traces hold and when their runs began."""
    written = rewrite(_dataset(tmp_path / "source", "run_a"), tmp_path / "written")
    paths = {view: next(written.glob(f"*.{view}.parquet")) for view in SAID}
    # The Parquet footer, and the Arrow schema that pq.read_table() takes the metadata of its table from.
    for footers in ({view: read(path).metadata for view, path in paths.items()} for read in (pq.read_metadata, pq.read_schema)):
        assert {view: {key: footers[view].get(key) for key in said} for view, said in SAID.items()} == SAID
        runs = pq.read_table(paths["mz"])["run_file_name"].to_pylist()
        assert json.loads(footers["mz"][b"acquisition_start"]) == dict.fromkeys(runs, ACQUIRED)


def test_a_written_back_mz_view_does_not_state_that_it_has_all_spectra(tmp_path):
    """Where it does, a spectrum it lacks was not measured, and the rows may be some of those there were."""
    source = _dataset(tmp_path / "source", "run_a", spectra=b"all_spectra")
    with qpx.open_dataset(str(source)) as dataset:
        footer = pq.read_metadata(dataset.save_structure(dataset.mz.to_arrow(), "mz")).metadata
    assert b"spectrum_content" not in footer and b"acquisition_start" in footer


def test_a_merge_of_copies_keeps_the_start_of_the_run_whose_rows_it_writes(tmp_path):
    """dedupe-identical writes those of the first dataset."""
    sources = [_dataset(tmp_path / start[:4], "run_a", start) for start in ("2025-01-01 00:00:00", ACQUIRED)]
    merged = _merged(tmp_path / "merged", *sources, on_collision="dedupe-identical")
    footer = pq.read_metadata(merged / "merged.mz.parquet").metadata
    assert json.loads(footer[b"acquisition_start"]) == {"run_a": "2025-01-01 00:00:00"}


def test_a_migration_describes_the_files_that_a_merge_numbered(tmp_path):
    """merged-1 and merged-2 are one view, which the rows of merged.ontology.parquet describe."""
    for name, composite in (("a", None), ("b", ("peptidoform", "charge", "run_file_name"))):
        (tmp_path / name).mkdir()
        with FeatureWriter(tmp_path / name / "exp.feature.parquet", identity_composite=composite) as writer:
            writer.write_batch([make_feature_record(run_file_name=name)])
        with OntologyWriter(tmp_path / name / "exp.ontology.parquet") as writer:
            writer.write_batch([{"field_name": "charge", "view": "feature", "source_column_name": "z", "source_tool": name}])
    merged = _merged(tmp_path / "merged", tmp_path / "a", tmp_path / "b")
    assert len(list(merged.glob("merged-*.feature.parquet"))) == 2
    rows = pq.read_table(_command("migrate").values[0](merged, tmp_path / "new") / "merged.ontology.parquet").to_pylist()
    assert [(row["source_column_name"], row["source_tool"]) for row in rows if row["field_name"] == "charge"] == [("z", "a;b")]


@pytest.mark.parametrize("rewrite", [_command("migrate"), _command("transform", "protein-properties")])
def test_a_step_after_a_merge_keeps_the_dataset_of_the_others(tmp_path, rewrite):
    """The provenance of a merged dataset has the column source_dataset, which the schema of the view has not."""
    merged = _merge(_dataset(tmp_path / "source", "run_a"), tmp_path / "merged")
    steps = pq.read_table(next(rewrite(merged, tmp_path / "written").glob("*.provenance.parquet")))
    assert steps["step_order"].to_pylist() == [1, 2, 3, 4]
    assert steps["source_dataset"].to_pylist() == ["source", "other", None, None]
