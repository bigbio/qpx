"""CLI command tests — convert, transform, query, info, validate, ontology."""

import csv
import io
import json
import re
from datetime import timedelta
from decimal import Decimal

import duckdb
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from click.testing import CliRunner

from qpx.cli.main import _empty_caches, qpx_main
from qpx.converters.cdap.base_adapter import CdapBaseAdapter
from qpx.converters.ptm import _from_proforma_cached

# ---------------------------------------------------------------------------
# Convert
# ---------------------------------------------------------------------------


def _assert_help(result, *options):
    """Verify CLI help renders and contains expected options."""
    if result.exit_code != 0:
        raise AssertionError(f"exit_code={result.exit_code}, output={result.output}")
    for opt in options:
        if opt not in result.output:
            raise AssertionError(f"Missing option {opt} in help output")


class TestDiaNNConvertCLI:
    def test_diann_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["convert", "diann", "--help"])
        _assert_help(result, "--report-path")


class TestMaxQuantConvertCLI:
    def test_maxquant_view_needs_its_input_file(self, tmp_path):
        """An unknown view, or one whose input file is not given, stops before anything is written."""
        msms = tmp_path / "msms.txt"
        msms.write_text("")
        base = ["convert", "maxquant", "--msms-file", str(msms), "--output-folder", str(tmp_path / "out"), "--view"]
        runner = CliRunner()

        assert runner.invoke(qpx_main, base + ["pgs"]).exit_code == 2
        missing = runner.invoke(qpx_main, base + ["pg"])
        assert missing.exit_code == 2
        assert "--view pg needs --protein-groups-file" in missing.output

    def test_maxquant_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["convert", "maxquant", "--help"])
        _assert_help(result, "--msms-file")


class TestFragPipeConvertCLI:
    def test_fragpipe_tmt_report_needs_the_annotation(self, tmp_path):
        """The report's channels take their samples from annotation.txt; without it the report would be dropped."""
        pg, report = tmp_path / "protein.tsv", tmp_path / "abundance_protein_MD.tsv"
        pg.write_text("")
        report.write_text("")
        result = CliRunner().invoke(
            qpx_main,
            ["convert", "fragpipe", "--pg-file", str(pg), "--tmt-report", str(report), "--output-folder", str(tmp_path / "out")],
        )
        assert result.exit_code == 2
        assert "--tmt-report needs --annotation-file" in result.output

    def test_fragpipe_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["convert", "fragpipe", "--help"])
        _assert_help(result, "--psm-file")

    def test_fragpipe_help_shows_new_options(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["convert", "fragpipe", "--help"])
        _assert_help(
            result,
            "--ion-file",
            "--pg-file",
            "--experiment-annotation-file",
        )
        assert "--peptide-file" not in result.output


class TestMzIdentMLConvertCLI:
    def test_mzidentml_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["convert", "mzidentml", "--help"])
        _assert_help(result, "--mzid-path")

    def test_mzidentml_help_shows_new_options(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["convert", "mzidentml", "--help"])
        _assert_help(result, "--mgf-path", "--include-spectra", "--project-accession")

    @pytest.mark.parametrize(
        "options, named",
        [
            (["--top-down", "--mgf-path", "{tmp}/a.mgf"], "--mgf-path"),
            (["--mzml-dir", "{tmp}"], "--mzml-dir"),
            (["--include-spectra", "--mzml-dir", "{tmp}"], "--mzml-dir"),
            (["--top-down", "--mzml-dir", "{tmp}"], "--mzml-dir"),
        ],
    )
    def test_an_input_of_the_other_mode_is_refused(self, tmp_path, options, named):
        """An input the chosen mode does not read stops the conversion instead of being ignored."""
        (tmp_path / "a.mzid").write_text("")
        (tmp_path / "a.mgf").write_text("")
        out = tmp_path / "out"
        args = ["convert", "mzidentml", "--mzid-path", str(tmp_path / "a.mzid"), "--output-folder", str(out)]
        result = CliRunner().invoke(qpx_main, args + [option.format(tmp=tmp_path) for option in options])
        assert result.exit_code == 2
        assert named in result.output
        assert not out.exists()


class TestSdrfConvertCLI:
    def test_sdrf_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["convert", "sdrf", "--help"])
        _assert_help(result, "--sdrf-file")


# ---------------------------------------------------------------------------
# Transform
# ---------------------------------------------------------------------------


class TestTransformGeneMapCLI:
    def test_genemap_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["transform", "gene-map", "--help"])
        _assert_help(result, "--parquet-path", "--dataset", "--in-place", "--fasta")

    def test_gene_map_requires_exactly_one_input_mode(self, tmp_path):
        fasta = tmp_path / "db.fasta"
        fasta.write_text(">sp|P12345|A_HUMAN a GN=BRCA1\nMKV\n")
        runner = CliRunner()

        neither = runner.invoke(qpx_main, ["transform", "gene-map", "--fasta", str(fasta)])
        assert neither.exit_code != 0
        assert "exactly one of --parquet-path or --dataset" in neither.output

        parquet = tmp_path / "openms.pg.parquet"
        parquet.touch()
        both = runner.invoke(
            qpx_main,
            [
                "transform",
                "gene-map",
                "--fasta",
                str(fasta),
                "--parquet-path",
                str(parquet),
                "--dataset",
                str(tmp_path),
            ],
        )
        assert both.exit_code != 0
        assert "exactly one of --parquet-path or --dataset" in both.output

    def test_gene_map_dataset_rejects_conflicting_destinations(self, tmp_path):
        """--in-place and --output-folder together, or a destination inside the source."""
        fasta = tmp_path / "db.fasta"
        fasta.write_text(">sp|P12345|A_HUMAN a GN=BRCA1\nMKV\n")
        data = tmp_path / "qpx_output"
        data.mkdir()
        (data / "openms.pg.parquet").touch()
        runner = CliRunner()

        base = ["transform", "gene-map", "--fasta", str(fasta), "--dataset", str(data)]

        both = runner.invoke(qpx_main, base + ["--in-place", "--output-folder", str(tmp_path / "out")])
        assert both.exit_code != 0
        assert "exactly one of --in-place or --output-folder" in both.output

        same = runner.invoke(qpx_main, base + ["--output-folder", str(data)])
        assert same.exit_code != 0
        assert "use --in-place" in same.output

        nested = runner.invoke(qpx_main, base + ["--output-folder", str(data / "annotated")])
        assert nested.exit_code != 0
        assert "must not be inside the dataset" in nested.output

    def test_gene_map_in_place_needs_a_dataset(self, tmp_path):
        """A single file is always written to --output-folder, so --in-place does not apply to it."""
        fasta = tmp_path / "db.fasta"
        fasta.write_text(">sp|P12345|A_HUMAN a GN=BRCA1\nMKV\n")
        parquet = tmp_path / "openms.pg.parquet"
        parquet.touch()
        result = CliRunner().invoke(
            qpx_main,
            [
                "transform",
                "gene-map",
                "--fasta",
                str(fasta),
                "--parquet-path",
                str(parquet),
                "--in-place",
                "--output-folder",
                str(tmp_path / "out"),
            ],
        )
        assert result.exit_code == 2
        assert "--in-place applies to --dataset only" in result.output

    def test_gene_map_dataset_requires_a_destination(self, tmp_path):
        fasta = tmp_path / "db.fasta"
        fasta.write_text(">sp|P12345|A_HUMAN a GN=BRCA1\nMKV\n")
        (tmp_path / "openms.pg.parquet").touch()

        runner = CliRunner()
        result = runner.invoke(
            qpx_main,
            ["transform", "gene-map", "--fasta", str(fasta), "--dataset", str(tmp_path)],
        )

        assert result.exit_code != 0
        assert "--in-place or --output-folder" in result.output


class TestTransformQuantifyCLI:
    def test_quantify_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["transform", "quantify", "--help"])
        _assert_help(result, "--feature-path", "--method", "--output")

    def test_quantify_help_shows_ibaq_options(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["transform", "quantify", "--help"])
        _assert_help(result, "--enzyme", "--min-aa", "--sdrf-file")

    def test_quantify_ignores_the_removed_ruler_options(self):
        args = ["transform", "quantify", "--organism", "mouse", "--ploidy=3", "--cpc", "100", "--help"]
        result = CliRunner().invoke(qpx_main, args)
        assert result.exit_code == 0, result.output
        for name in ("--organism", "--ploidy", "--cpc"):
            assert f"WARNING: {name} is deprecated and ignored" in result.stderr

    def test_ibaq_validation_does_not_require_directlfq_helper(self, monkeypatch, tmp_path):
        """iBAQ availability must not depend on a DirectLFQ-only helper."""
        import sys
        from types import ModuleType

        from qpx.cli.transform.quantify import _validate_quantify_inputs

        mokume = ModuleType("mokume")
        mokume.__path__ = []
        quantification = ModuleType("mokume.quantification")
        monkeypatch.setitem(sys.modules, "mokume", mokume)
        monkeypatch.setitem(sys.modules, "mokume.quantification", quantification)

        _validate_quantify_inputs("ibaq", tmp_path / "database.fasta")

    def test_quantify_maps_tmt_channels_to_sdrf_samples(self, tmp_path):
        """SDRF run/channel pairs restore biological samples and conditions."""

        from qpx.cli.transform.quantify import _qpx_feature_to_peptide_df

        feature_path = tmp_path / "feature.parquet"
        pd.DataFrame(
            {
                "sequence": ["PEPTIDEK"],
                "anchor_protein": ["P1"],
                "run_file_name": ["fraction1"],
                "is_decoy": [False],
                "intensities": [
                    [
                        {"label": "TMT126", "intensity": 100.0},
                        {"label": "TMT127N", "intensity": 200.0},
                    ]
                ],
            }
        ).to_parquet(feature_path, index=False)
        sdrf_path = tmp_path / "experiment.sdrf.tsv"
        pd.DataFrame(
            {
                "source name": ["sample-a", "sample-b"],
                "comment[data file]": ["fraction1.raw", "fraction1.raw"],
                "comment[label]": ["TMT126", "TMT127N"],
                "factor value[disease]": ["control", "case"],
            }
        ).to_csv(sdrf_path, sep="\t", index=False)

        result = _qpx_feature_to_peptide_df(feature_path, sdrf_path)

        observed = result[["SampleID", "Condition", "NormIntensity"]].to_dict("records")
        expected = [
            {"SampleID": "sample-a", "Condition": "control", "NormIntensity": 100.0},
            {"SampleID": "sample-b", "Condition": "case", "NormIntensity": 200.0},
        ]
        if observed != expected:
            raise AssertionError(f"Unexpected SDRF mapping: {observed!r}")

    def test_quantify_marks_condition_unavailable_without_sdrf(self, tmp_path):
        """Standalone Feature input supplies an explicit missing condition."""

        from qpx.cli.transform.quantify import _qpx_feature_to_peptide_df

        feature_path = tmp_path / "feature.parquet"
        pd.DataFrame(
            {
                "sequence": ["PEPTIDEK"],
                "anchor_protein": ["P1"],
                "run_file_name": ["run1"],
                "intensities": [[{"label": "TMT126", "intensity": 100.0}]],
            }
        ).to_parquet(feature_path, index=False)

        result = _qpx_feature_to_peptide_df(feature_path)

        if result.loc[0, "Condition"] != "not available":
            raise AssertionError("Missing SDRF condition was not marked unavailable")

    def test_quantify_flattens_quantified_target_entries(self, tmp_path):
        """Every positive target intensity becomes one row keyed by run and label."""

        from qpx.cli.transform.quantify import _qpx_feature_to_peptide_df

        feature_path = tmp_path / "feature.parquet"
        pd.DataFrame(
            {
                "sequence": ["AAK", "CCK", "DDK", "EEK", "FFK"],
                "anchor_protein": ["P1", "P2", "P3", "P4", None],
                "run_file_name": ["run1", "run2", "run1", "run2", "run1"],
                "is_decoy": [False, False, True, False, False],
                "intensities": [
                    [{"label": "TMT126", "intensity": 10.0}, {"label": "TMT127N", "intensity": 0.0}],
                    [{"label": "TMT127N", "intensity": None}, {"label": "TMT126", "intensity": 5.0}],
                    [{"label": "TMT126", "intensity": 7.0}],
                    [],
                    [{"label": "TMT126", "intensity": 3.0}],
                ],
            }
        ).to_parquet(feature_path, index=False)

        result = _qpx_feature_to_peptide_df(feature_path)

        observed = result[["ProteinName", "NormIntensity", "SampleID"]].to_dict("records")
        expected = [
            {"ProteinName": "P1", "NormIntensity": 10.0, "SampleID": "run1::TMT126"},
            {"ProteinName": "P2", "NormIntensity": 5.0, "SampleID": "run2::TMT126"},
        ]
        if observed != expected:
            raise AssertionError(f"Unexpected flattened rows: {observed!r}")


class TestTransformNormalizeAccessionsCLI:
    def test_normalize_accessions_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["transform", "normalize-accessions", "--help"])
        _assert_help(result, "--dataset", "--in-place", "--output-folder")

    def test_normalize_accessions_takes_one_destination(self, tmp_path):
        result = CliRunner().invoke(
            qpx_main,
            [
                "transform",
                "normalize-accessions",
                "--dataset",
                str(tmp_path),
                "--in-place",
                "--output-folder",
                str(tmp_path.parent / "out"),
            ],
        )
        assert result.exit_code == 2
        assert "exactly one of --in-place or --output-folder" in result.output

    def test_normalize_accessions_discovers_openms_prefix(self, tmp_path, monkeypatch):
        (tmp_path / "openms.feature.parquet").touch()
        (tmp_path / "openms.pg.parquet").touch()
        normalized = []

        def fake_normalize(**kwargs):
            normalized.append(kwargs["parquet_path"].name)
            return {"rows": 1, "accessions_changed": 0, "distinct_changed": 0}

        monkeypatch.setattr("qpx.transforms.accession_normalizer.normalize_parquet", fake_normalize)

        runner = CliRunner()
        result = runner.invoke(
            qpx_main,
            ["transform", "normalize-accessions", "--dataset", str(tmp_path), "--in-place"],
        )

        assert result.exit_code == 0, result.output
        assert normalized == ["openms.feature.parquet", "openms.pg.parquet"]

    @pytest.mark.parametrize("in_place", [False, True])
    def test_normalize_accessions_preserves_site_proteoform_pg_links(self, tmp_path, in_place):
        """Normalize linked site/proteoform accessions without changing ids or other fields."""
        import pyarrow.parquet as pq

        from qpx.dataset import Dataset
        from qpx.writers import FeatureWriter, PgWriter, ProteoformWriter, SiteWriter
        from tests.conftest import make_feature_record, make_pg_record
        from tests.unit.test_site_proteoform import make_proteoform_record, make_site_record

        source = tmp_path / "input"
        source.mkdir()
        family, protein, accession = "sp|P04637|P53_HUMAN", "sp|P04637-2|P53_HUMAN", "sp|P04637-3|P53_HUMAN"
        with PgWriter(source / "exp.pg.parquet") as writer:
            writer.write_batch([make_pg_record(anchor_protein=family, pg_accessions=[family, protein], intensities=[])])
        pg_id = pq.read_table(source / "exp.pg.parquet").column("pg_id")[0].as_py()
        feature = make_feature_record(anchor_protein=family)
        feature["pg_accessions"] = [{"accession": a, "start": None, "end": None} for a in (family, protein)]
        feature["pg_ids"] = [pg_id]
        records = {
            "feature": (FeatureWriter, feature),
            "site": (SiteWriter, make_site_record(protein_accession=protein, family=family, pg_id=pg_id)),
            "proteoform": (
                ProteoformWriter,
                make_proteoform_record(family=family, accession=accession, kind="isoform", pg_id=pg_id),
            ),
        }
        for view, (writer_class, record) in records.items():
            with writer_class(source / f"exp.{view}.parquet") as writer:
                writer.write_batch([record])
        before = {view: pq.read_table(source / f"exp.{view}.parquet") for view in ("site", "proteoform")}
        with Dataset(source) as dataset:
            assert all(result.is_valid for result in dataset.validate(strict=True).values())
        output = source if in_place else tmp_path / "output"
        destination = ["--in-place"] if in_place else ["--output-folder", str(output)]
        result = CliRunner().invoke(qpx_main, ["transform", "normalize-accessions", "--dataset", str(source), *destination])
        assert result.exit_code == 0, result.output
        with Dataset(output) as dataset:
            validation = dataset.validate(strict=True)
            assert all(result.is_valid for result in validation.values()), validation
        expected = {
            "site": {"protein_accession": "P04637-2", "family": "P04637"},
            "proteoform": {"family": "P04637", "accession": "P04637-3"},
        }
        for view, columns in expected.items():
            table = pq.read_table(output / f"exp.{view}.parquet")
            for name, value in columns.items():
                assert table.column(name).to_pylist() == [value]
            assert table.drop(list(columns)).equals(before[view].drop(list(columns)))
            assert f"exp.{view}.parquet: 1 rows, 1 accessions normalized" in result.output


class TestTransformUpdateMetadataCLI:
    def test_update_metadata_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["transform", "update-metadata", "--help"])
        _assert_help(result, "--dataset", "--sdrf-file", "--old-sdrf-file", "--force")


# ---------------------------------------------------------------------------
# Query
# ---------------------------------------------------------------------------


class TestQuerySqlCLI:
    def test_sql_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["query", "sql", "--help"])
        _assert_help(result, "--dataset", "--sql")


class TestQueryFilterCLI:
    def test_filter_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["query", "filter", "--help"])
        _assert_help(result, "--dataset", "--view", "--condition")

    def test_filter_reads_dataset_metadata(self, dataset_dir):
        """The canonical dataset name resolves to the dataset_meta accessor."""
        runner = CliRunner()
        result = runner.invoke(
            qpx_main,
            [
                "query",
                "filter",
                "--dataset",
                str(dataset_dir),
                "--view",
                "dataset",
                "--condition",
                "project_accession IS NOT NULL",
                "--output-format",
                "json",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "project_accession" in result.output

    def test_filter_limit_zero_returns_no_rows(self, dataset_dir):
        result = CliRunner().invoke(
            qpx_main,
            ["query", "filter", "--dataset", str(dataset_dir), "--view", "feature", "--condition", "true", "--limit", "0"],
        )
        assert result.exit_code == 0, result.output
        assert "--- 0 rows ---" in result.output

    @pytest.mark.parametrize(
        "command", [["sql", "--sql", "SELECT 1 AS n"], ["filter", "--view", "feature", "--condition", "true"]]
    )
    def test_parquet_needs_an_output_file(self, dataset_dir, command):
        """Parquet goes to a file only, never to stdout as CSV."""
        name, *options = command
        result = CliRunner().invoke(
            qpx_main, ["query", name, "--dataset", str(dataset_dir), *options, "--output-format", "parquet"]
        )
        assert result.exit_code == 2
        assert "--output-format parquet needs --output" in result.output


class TestQueryHeadCLI:
    def test_head_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["query", "head", "--help"])
        _assert_help(result, "--dataset", "--view")

    def test_head_reads_dataset_metadata(self, dataset_dir):
        """Query head accepts the canonical dataset structure name."""
        runner = CliRunner()
        result = runner.invoke(
            qpx_main,
            [
                "query",
                "head",
                "--dataset",
                str(dataset_dir),
                "--view",
                "dataset",
                "--output-format",
                "csv",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "project_accession" in result.output


# ---------------------------------------------------------------------------
# Info
# ---------------------------------------------------------------------------


class TestInfoCLI:
    def test_info_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["info", "--help"])
        _assert_help(result, "--dataset")

    def test_info_counts_every_shard(self, tmp_path):
        """A view split over several files reports the rows of all of them."""
        from qpx.writers.psm import PsmWriter
        from tests.conftest import make_psm_record

        for shard, scan in (("a", 1001), ("b", 1002)):
            with PsmWriter(tmp_path / f"{shard}.psm.parquet") as writer:
                writer.write_batch([make_psm_record(scan=[scan])])

        result = CliRunner().invoke(qpx_main, ["info", "--dataset", str(tmp_path)])

        assert result.exit_code == 0, result.output
        assert re.search(r"^\s*psm\s+2\s", result.output, re.MULTILINE), result.output

    def test_info_schema_reads_the_dataset_view(self, dataset_dir):
        result = CliRunner().invoke(qpx_main, ["info", "schema", "--dataset", str(dataset_dir), "--view", "dataset"])
        assert result.exit_code == 0, result.output
        assert "project_accession" in result.output

    def test_info_schema_canonical_needs_a_view(self, dataset_dir):
        result = CliRunner().invoke(qpx_main, ["info", "schema", "--dataset", str(dataset_dir), "--canonical"])
        assert result.exit_code == 2
        assert "--canonical needs --view" in result.output

    def test_info_reads_a_partitioned_view(self, dataset_dir):
        """A Hive-partitioned view is a directory: its schema has the partition column, its metadata every file."""
        import pyarrow.parquet as pq

        from qpx.writers.base import BaseWriter

        feature_file = next(dataset_dir.glob("*.feature.parquet"))
        table = pq.read_table(feature_file)
        feature_file.unlink()
        BaseWriter.write_partitioned(table, dataset_dir / "feature", ["run_file_name"])
        runner = CliRunner()

        schema = runner.invoke(qpx_main, ["info", "schema", "--dataset", str(dataset_dir), "--view", "feature"])
        assert schema.exit_code == 0, schema.output
        assert re.search(r"\brun_file_name\s+string", schema.output), schema.output

        metadata = runner.invoke(qpx_main, ["info", "metadata", "--dataset", str(dataset_dir)])
        assert metadata.exit_code == 0, metadata.output
        parts = sorted((dataset_dir / "feature").rglob("*.parquet"))
        assert len(parts) > 1
        assert all(str(part) in metadata.output for part in parts)

    def test_info_schema_gives_run_names_that_look_numeric_as_strings(self, dataset_dir):
        """Run names such as '001' partition a view; the schema types them as queries read them, as strings."""
        import pyarrow as pa
        import pyarrow.parquet as pq

        from qpx.writers import FeatureWriter

        feature_file = next(dataset_dir.glob("*.feature.parquet"))
        table = pq.read_table(feature_file)
        index = table.schema.get_field_index("run_file_name")
        runs = [name.removeprefix("run_").zfill(3) for name in table.column(index).to_pylist()]
        table = table.set_column(index, table.schema.field(index), pa.array(runs, pa.string()))
        feature_file.unlink()
        FeatureWriter.write_partitioned(table, dataset_dir / "feature", ["run_file_name"])

        schema = CliRunner().invoke(qpx_main, ["info", "schema", "--dataset", str(dataset_dir), "--view", "feature"])
        assert schema.exit_code == 0, schema.output
        assert re.search(r"\brun_file_name\s+string", schema.output), schema.output

    def test_info_schema_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["info", "schema", "--help"])
        _assert_help(result, "--dataset")

    def test_info_metadata_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["info", "metadata", "--help"])
        _assert_help(result, "--file")


# ---------------------------------------------------------------------------
# Validate
# ---------------------------------------------------------------------------


class TestValidateCLI:
    def test_validate_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["validate", "--help"])
        _assert_help(result, "--dataset", "--file", "--view", "--semantic")

    def test_validate_semantic_fails_a_wrong_calculated_mz(self, tmp_path):
        """--semantic checks calculated_mz against the peptidoform; the default run does not."""
        from qpx.writers import FeatureWriter
        from tests.conftest import make_feature_record

        path = tmp_path / "a.feature.parquet"
        with FeatureWriter(path) as w:
            w.write_batch([make_feature_record(calculated_mz=500.0, observed_mz=500.0)])
        runner = CliRunner()
        assert runner.invoke(qpx_main, ["validate", "--file", str(path)]).exit_code == 0
        result = runner.invoke(qpx_main, ["validate", "--file", str(path), "--semantic"])
        assert result.exit_code == 1
        assert "calculated_mz" in result.output

    def test_validate_file_as_the_given_view(self, tmp_path):
        """--view names the view of a file whose name does not, and overrides the one it does."""
        from qpx.writers import FeatureWriter
        from tests.conftest import make_feature_record

        path = tmp_path / "features.parquet"
        with FeatureWriter(path) as w:
            w.write_batch([make_feature_record()])
        runner = CliRunner()

        assert runner.invoke(qpx_main, ["validate", "--file", str(path)]).exit_code == 1
        as_feature = runner.invoke(qpx_main, ["validate", "--file", str(path), "--view", "feature"])
        assert as_feature.exit_code == 0, as_feature.output
        as_psm = runner.invoke(qpx_main, ["validate", "--file", str(path), "--view", "psm"])
        assert as_psm.exit_code == 1
        assert "psm: INVALID" in as_psm.output

    def test_validate_reports_an_unreadable_file(self, tmp_path):
        """A pre-1.1 pg file is reported as invalid, without a traceback."""
        from tests.unit.test_version import _write_old_pg_file

        path = tmp_path / "old.pg.parquet"
        _write_old_pg_file(path)
        result = CliRunner().invoke(qpx_main, ["validate", "--file", str(path)])
        assert result.exit_code == 1
        assert isinstance(result.exception, SystemExit)
        assert "pg: INVALID" in result.output
        assert "could not be read" in result.output


# ---------------------------------------------------------------------------
# Ontology
# ---------------------------------------------------------------------------


class TestOntologyCLI:
    def test_ontology_info_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["ontology", "info", "--help"])
        _assert_help(result, "--source")

    def test_ontology_search_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["ontology", "search", "--help"])
        _assert_help(result, "--source", "--top-k")

    def test_ontology_update_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["ontology", "update", "--help"])
        _assert_help(result, "--source")

    def test_ontology_build_help_renders(self):
        runner = CliRunner()
        result = runner.invoke(qpx_main, ["ontology", "build", "--help"])
        _assert_help(result, "--source", "--all-sources")

    def test_ontology_build_asks_for_its_sources(self):
        """Rebuilding every packaged ontology has to be asked for by name."""
        result = CliRunner().invoke(qpx_main, ["ontology", "build"])
        assert result.exit_code == 2
        assert "Provide --source <name> or --all-sources." in result.output


class TestStructureChoicesMatchTheRegistry:
    """CLI structure choices must be derived, not hand-maintained.

    pepmap was registered in Dataset._STRUCTURE_REGISTRY and exposed on the
    public API while both CLIs rejected it, because each kept its own literal
    list (bigbio/qpx#289).
    """

    def test_validate_offers_every_registered_structure(self):
        from qpx.cli.validate import _VALID_STRUCTURES
        from qpx.dataset import Dataset

        assert set(_VALID_STRUCTURES) == set(Dataset._STRUCTURE_REGISTRY)

    def test_query_offers_every_registered_structure(self):
        from qpx.cli.query import _VALID_STRUCTURES
        from qpx.dataset import Dataset

        assert set(_VALID_STRUCTURES) == set(Dataset._STRUCTURE_REGISTRY)

    def test_info_schema_offers_every_registered_structure(self):
        from qpx.cli.info import _VALID_STRUCTURES
        from qpx.dataset import Dataset

        assert set(_VALID_STRUCTURES) == set(Dataset._STRUCTURE_REGISTRY)

    def test_pepmap_is_accepted(self):
        """The structure that exposed the drift."""
        from qpx.cli.query import _VALID_STRUCTURES as query_structures
        from qpx.cli.validate import _VALID_STRUCTURES as validate_structures

        assert "pepmap" in validate_structures
        assert "pepmap" in query_structures


def test_query_json_writes_ids_as_decimal_strings():
    """A JavaScript number rounds a 64-bit id, so JSON carries it as a string."""
    from qpx.cli.query import _json_records

    rows = [(9007199254740993, [9007199254740995], 2), (None, None, 3)]
    records = json.loads(_json_records(["feature_id", "psm_ids", "charge"], rows))
    assert records[0] == {"feature_id": "9007199254740993", "psm_ids": ["9007199254740995"], "charge": 2}
    assert records[1]["feature_id"] is None
    assert records[1]["psm_ids"] is None


def test_query_json_keeps_a_count_named_like_an_id_list():
    """Only a list column is an id list: a count aliased n_psm_ids stays a number."""
    from qpx.cli.query import _json_records

    assert json.loads(_json_records(["n_psm_ids"], [(3,)])) == [{"n_psm_ids": 3}]


def test_query_json_keeps_every_digit_of_a_float_and_writes_nan_as_null():
    """A PEP of 1e-15 is not 0, and a JSON reader cannot read NaN."""
    from qpx.cli.query import _json_records

    rows = [(value,) for value in (1.0148e-15, 4.9432e-11, 0.123456789012345678, float("nan"), None)]
    assert [row["posterior_error_probability"] for row in json.loads(_json_records(["posterior_error_probability"], rows))] == [
        1.0148e-15,
        4.9432e-11,
        0.123456789012345678,
        None,
        None,
    ]


def test_query_parquet_keeps_the_arrow_types_of_the_result(tmp_path):
    """Written without pandas, an empty list column stays a typed list and an integer list stays int64."""
    dataset = tmp_path / "ds"
    dataset.mkdir()
    pq.write_table(
        pa.table({"psm_id": pa.array([1, 2], pa.int64()), "scan": pa.array([[7], None], pa.list_(pa.int64()))}),
        dataset / "x.psm.parquet",
    )
    out = tmp_path / "out.parquet"
    sql = "SELECT psm_id, scan, CAST(NULL AS INTEGER[]) AS empty FROM psm ORDER BY psm_id"
    result = CliRunner().invoke(
        qpx_main, ["query", "sql", "--dataset", str(dataset), "--sql", sql, "--output-format", "parquet", "--output", str(out)]
    )
    assert result.exit_code == 0, result.output
    schema = pq.read_schema(out)
    assert schema.field("scan").type == pa.list_(pa.int64())
    assert schema.field("empty").type == pa.list_(pa.int32())


def _query_json(tmp_path, sql):
    """The JSON that qpxc query sql writes for *sql* on a one-PSM dataset."""
    dataset = tmp_path / "ds"
    dataset.mkdir()
    pq.write_table(pa.table({"psm_id": pa.array([1], pa.int64())}), dataset / "x.psm.parquet")
    out = tmp_path / "out.json"
    result = CliRunner().invoke(
        qpx_main, ["query", "sql", "--dataset", str(dataset), "--sql", sql, "--output-format", "json", "--output", str(out)]
    )
    assert result.exit_code == 0, result.output
    return json.loads(out.read_text())


def test_query_json_writes_a_map_as_an_object_and_its_nan_as_null(tmp_path):
    """dataset.file_row_counts is a map; a NaN nested in it is not JSON either, and a decimal is a number."""
    sql = "SELECT map(['x.psm.parquet'], [10]) AS counts, map(['m'], ['NaN'::DOUBLE]) AS m, 0.01 AS t"
    assert _query_json(tmp_path, sql) == [{"counts": {"x.psm.parquet": 10}, "m": {"m": None}, "t": 0.01}]


def test_query_json_writes_maps_unions_and_id_arrays_as_a_dataframe_did(tmp_path):
    """Map keys become text as in a DataFrame, a TIMETZ key with its offset; list keys, or keys that repeat as text,
    keep keys and values.

    A union is its member, so a NaN in a map in it is null too; ids in an array or a HUGEINT are strings, and
    integers keep every digit, as a HUGEINT sum above 2**53 or the extremes of HUGEINT and UHUGEINT, and a BLOB
    is its UTF-8 text.
    """
    sql = (
        "SELECT map([0.01], [1]) AS d, map(['NaN'::DOUBLE], ['x']) AS n, map([TIMESTAMP '2026-12-20 13:00:56'], [2]) AS t, "
        "map([TIMETZ '10:00:00+03', TIMETZ '10:00:00+04'], [1, 2]) AS tz, "
        "map([[1, 2]], [5]) AS l, union_value(m := map(['x'], ['NaN'::DOUBLE])) AS u, [2::BIGINT ** 60]::BIGINT[1] AS psm_ids, "
        "map([union_value(k := 1)::UNION(k INTEGER, s VARCHAR), union_value(s := '1'), union_value(s := 'feature_id')], "
        "[10, 20, 9007199254740993]) AS k, "
        "(2::BIGINT ** 60)::HUGEINT AS feature_id, [(2::BIGINT ** 60)::HUGEINT] AS pg_ids, sum(x) AS total, "
        "'-170141183460469231731687303715884105728'::HUGEINT AS low, "
        "340282366920938463463374607431768211455::UHUGEINT AS high, map(['a'::BLOB], ['\\xFF'::BLOB]) AS b "
        "FROM (VALUES (9007199254740992::BIGINT), (1)) t(x)"
    )
    assert _query_json(tmp_path, sql) == [
        {
            "d": {"0.01": 1},
            "n": {"nan": "x"},
            "t": {"2026-12-20 13:00:56": 2},
            "tz": {"10:00:00+03:00": 1, "10:00:00+04:00": 2},
            "l": {"key": [[1, 2]], "value": [5]},
            "u": {"x": None},
            "psm_ids": [str(2**60)],
            "k": {"key": [1, "1", "feature_id"], "value": [10, 20, "9007199254740993"]},
            "feature_id": str(2**60),
            "pg_ids": [str(2**60)],
            "total": 2**53 + 1,
            "low": -(2**127),
            "high": 2**128 - 1,
            "b": {"a": "\\xff"},
        }
    ]


def test_query_json_writes_repeated_and_nested_ids_as_strings(tmp_path):
    """A repeated id column numbered psm_id_1 and the feature_id of an XIC feature score are ids too."""
    sql = "SELECT psm_id, psm_id, [{'feature_id': 9007199254740993::BIGINT, 'score': 0.5}] AS feature_scores FROM psm"
    assert _query_json(tmp_path, sql) == [
        {"psm_id": "1", "psm_id_1": "1", "feature_scores": [{"feature_id": "9007199254740993", "score": 0.5}]}
    ]


def test_query_json_runs_the_statements_once(tmp_path):
    """The statements before the query run once: the INSERT adds one row, not two, also when a TIME_NS column is cast."""
    sql = "CREATE TABLE t (i INTEGER); INSERT INTO t VALUES (42); SELECT count(*) AS n, TIME_NS '01:02:03.123456789' AS t FROM t"
    assert _query_json(tmp_path, sql) == [{"n": 1, "t": "01:02:03.123456789"}]


def _query(tmp_path, sql, fmt):
    """What qpxc query sql writes as *fmt* for *sql* on a one-PSM dataset: text, Parquet rows, or the failed run."""
    dataset = tmp_path / "ds"
    dataset.mkdir()
    pq.write_table(pa.table({"psm_id": pa.array([1], pa.int64())}), dataset / "x.psm.parquet")
    out = tmp_path / f"out.{fmt}"
    result = CliRunner().invoke(
        qpx_main, ["query", "sql", "--dataset", str(dataset), "--sql", sql, "--output-format", fmt, "--output", str(out)]
    )
    if result.exit_code != 0:
        return result
    return pq.read_table(out) if fmt == "parquet" else out.read_text()


@pytest.mark.parametrize(
    ("columns", "limit", "rows"),
    [
        ("psm_id,psm_id", 1, [{"psm_id": "9007199254740993", "psm_id_1": "9007199254740993"}]),
        ("unnest(mz_array) AS mz", 1, [{"mz": 100.5}]),
        ("count(*) AS n", 1, [{"n": 2}]),
        ("count(*) AS n", 0, []),
    ],
    ids=["repeated-id", "unnest", "aggregate", "aggregate-limit-0"],
)
def test_query_filter_limits_the_rows_it_writes(tmp_path, columns, limit, rows):
    """The limit ends the outer SELECT: a repeated column keeps its id name, and an unnest or aggregate in --columns
    is limited as written, not computed over the limited rows."""
    dataset = tmp_path / "ds"
    dataset.mkdir()
    pq.write_table(
        pa.table(
            {
                "psm_id": pa.array([9007199254740993, 9007199254740995], pa.int64()),
                "mz_array": pa.array([[100.5, 200.5], [300.5]], pa.list_(pa.float64())),
            }
        ),
        dataset / "x.psm.parquet",
    )
    out = tmp_path / "out.json"
    result = CliRunner().invoke(
        qpx_main,
        ["query", "filter", "--dataset", str(dataset), "--view", "psm", "--condition", "psm_id > 0", "--columns", columns]
        + ["--limit", str(limit), "--output-format", "json", "--output", str(out)],
    )
    assert result.exit_code == 0, result.output
    assert json.loads(out.read_text()) == rows


@pytest.mark.parametrize("fmt", ["csv", "tsv"])
def test_query_csv_writes_every_element_and_digit_of_an_array(tmp_path, fmt):
    """numpy shortens an array past 1,000 elements to its ends and its floats to 8 digits; a spectrum has more peaks."""
    text = _query(tmp_path, "SELECT range(1001) AS l, {'ids': range(1001)} AS s, [0.123456789012345678]::DOUBLE[] AS d", fmt)
    assert "..." not in text
    assert text.count(" 999 ") == 1 and text.count(" 999,") == 1
    assert "[0.12345678901234568]" in text


@pytest.mark.parametrize("fmt", ["csv", "tsv"])
@pytest.mark.parametrize("to_file", [True, False], ids=["file", "stdout"])
def test_query_csv_keeps_every_digit_of_a_bigint_sum(tmp_path, fmt, to_file):
    """A sum of BIGINT is a HUGEINT, which a DataFrame holds as a float: 2**53 + 1 was written as 9007199254740992.0."""
    sql = "SELECT sum(x) AS total FROM (VALUES (9007199254740992::BIGINT), (1::BIGINT)) t(x)"
    if to_file:
        text = _query(tmp_path, sql, fmt)
    else:
        pq.write_table(pa.table({"psm_id": pa.array([1], pa.int64())}), tmp_path / "x.psm.parquet")
        result = CliRunner().invoke(qpx_main, ["query", "sql", "--dataset", str(tmp_path), "--sql", sql, "--output-format", fmt])
        assert result.exit_code == 0, result.output
        text = result.stdout
    assert "total\n9007199254740993\n" in text


def test_query_head_csv_keeps_every_digit_of_a_hugeint(tmp_path):
    """query head writes CSV as query sql does."""
    pq.write_table(pa.table({"psm_id": pa.array([9007199254740993], pa.int64())}), tmp_path / "x.psm.parquet")
    result = CliRunner().invoke(
        qpx_main,
        ["query", "head", "--dataset", str(tmp_path), "--view", "psm", "--columns", "psm_id::HUGEINT AS h"]
        + ["--output-format", "csv"],
    )
    assert result.exit_code == 0, result.output
    assert "h\n9007199254740993\n" in result.stdout


@pytest.mark.parametrize("fmt", ["csv", "tsv"])
def test_query_csv_writes_wide_numbers_as_duckdb_text(tmp_path, fmt):
    """A HUGEINT, UHUGEINT or DECIMAL, and a list of them, is DuckDB's text of it, where a DataFrame rounded it to a
    float or refused a UHUGEINT."""
    sql = (
        "SELECT 9007199254740993::HUGEINT AS feature_id, 340282366920938463463374607431768211455::UHUGEINT AS u, "
        "12345678901234567890.12::DECIMAL(38, 2) AS d, [9007199254740993::HUGEINT, NULL] AS l, NULL::HUGEINT AS n, 3 AS i"
    )
    rows = list(csv.reader(io.StringIO(_query(tmp_path, sql, fmt)), delimiter="\t" if fmt == "tsv" else ","))
    assert rows == [
        ["feature_id", "u", "d", "l", "n", "i"],
        ["9007199254740993", "340282366920938463463374607431768211455", "12345678901234567890.12"]
        + ["[9007199254740993, NULL]", "", "3"],
    ]


def test_query_csv_writes_nanoseconds_bits_and_bignums_as_duckdb_text(tmp_path):
    """A BIGNUM, TIME_NS, BIT or TIMETZ, and a list of them, a TIME_NS or TIMESTAMP_NS in a struct, map or union, and a
    BIGNUM map key, is DuckDB's text of it, where a DataFrame refused a BIGNUM or TIMETZ, kept microseconds and wrote a
    BIT's bytes."""
    sql = (
        "SELECT 123456789012345678901234567890123456789::BIGNUM AS big, [TIME_NS '03:04:05.123456789'] AS t, "
        "'101'::BIT AS b, TIMETZ '03:04:05+04' AS tz, {'s': TIMESTAMP_NS '2026-01-01 01:01:01.123456789', 'd': 1.5} AS st, "
        "map(['k'], [TIME_NS '03:04:05.000000001']) AS m, union_value(u := TIME_NS '03:04:05.123456789') AS un, "
        "map([5::BIGNUM], [1]) AS bk"
    )
    rows = list(csv.reader(io.StringIO(_query(tmp_path, sql, "csv"))))
    assert rows[1] == [
        "123456789012345678901234567890123456789",
        "['03:04:05.123456789']",
        "101",
        "03:04:05+04",
        "{'s': '2026-01-01 01:01:01.123456789', 'd': Decimal('1.5')}",
        "{'k': '03:04:05.000000001'}",
        "03:04:05.123456789",
        "{'5': 1}",
    ]


def test_query_json_writes_decimals_in_their_own_digits_and_nanoseconds_as_text(tmp_path):
    """A decimal is a number of its digits, where a float rounded it past 15 to 17, and whole when its value is, an id
    too; a TIME_NS or TIMESTAMP_NS is DuckDB's text of it, where Python kept microseconds, and keys that differed in
    their nanoseconds only stay apart. A TIME_NS or BIGNUM map key, which stopped it, is text too, as is a union key of
    one member; a union of several members in a map key, also in a list or in the values of a map in it, stays as it
    was, as text it would equal the other key, and is text in a map value."""
    sql = (
        "SELECT 12345678901234567890.12::DECIMAL(38, 2) AS d, 9007199254740993.00::DECIMAL(38, 2) AS w, 0.10 AS t, "
        "0.00000001::DECIMAL(18, 8) AS e, 5.00::DECIMAL(10, 2) AS feature_id, TIME_NS '03:04:05.123456789' AS tn, "
        "[TIMESTAMP_NS '2026-01-01 01:01:01.123456789'] AS ts, "
        "map([TIMESTAMP_NS '2026-01-01 01:01:01.000000001', TIMESTAMP_NS '2026-01-01 01:01:01.000000002'], [1, 2]) AS k, "
        "map([union_value(t := TIMESTAMP_NS '2026-01-01 01:01:01.123456789')::UNION(t TIMESTAMP_NS, s VARCHAR), "
        "union_value(s := '2026-01-01 01:01:01.123456789')], [1, 2]) AS uk, "
        "map([TIME_NS '03:04:05'], [1]) AS tk, map([5::BIGNUM], [2]) AS bk, "
        "map([union_value(t := TIMESTAMP_NS '2026-01-01 00:00:00.000000001'), "
        "union_value(t := TIMESTAMP_NS '2026-01-01 00:00:00.000000002')], [1, 2]) AS ok, "
        "map([[union_value(t := TIME_NS '01:02:03.123456789')::UNION(t TIME_NS, s VARCHAR)], "
        "[union_value(s := '01:02:03.123456789')]], [1, 2]) AS lk, map([[map(['k'], [u])]], [u]) AS mk "
        "FROM (SELECT union_value(t := TIME_NS '01:02:03.123456789')::UNION(t TIME_NS, s VARCHAR) AS u)"
    )
    text = _query(tmp_path, sql, "json")
    assert '"d": 12345678901234567890.12,' in text and '"w": 9007199254740993,' in text
    assert '"t": 0.10,' in text and '"e": 1E-8,' in text
    assert json.loads(text, parse_float=Decimal) == [
        {
            "d": Decimal("12345678901234567890.12"),
            "w": 9007199254740993,
            "t": Decimal("0.10"),
            "e": Decimal("1E-8"),
            "feature_id": "5",
            "tn": "03:04:05.123456789",
            "ts": ["2026-01-01 01:01:01.123456789"],
            "k": {"2026-01-01 01:01:01.000000001": 1, "2026-01-01 01:01:01.000000002": 2},
            "uk": {"2026-01-01 01:01:01.123456": 1, "2026-01-01 01:01:01.123456789": 2},
            "tk": {"03:04:05": 1},
            "bk": {"5": 2},
            "ok": {"2026-01-01 00:00:00.000000001": 1, "2026-01-01 00:00:00.000000002": 2},
            "lk": {"key": [["01:02:03.123456"], ["01:02:03.123456789"]], "value": [1, 2]},
            "mk": {"key": [[{"k": "01:02:03.123456"}]], "value": ["01:02:03.123456789"]},
        }
    ]


def test_query_filter_limits_the_rows_of_a_condition_ending_in_a_comment(tmp_path):
    """A -- comment at the end of the condition does not comment out the limit."""
    dataset = tmp_path / "ds"
    dataset.mkdir()
    pq.write_table(pa.table({"psm_id": pa.array([1, 2], pa.int64())}), dataset / "x.psm.parquet")
    out = tmp_path / "out.json"
    result = CliRunner().invoke(
        qpx_main,
        ["query", "filter", "--dataset", str(dataset), "--view", "psm", "--condition", "psm_id > 0 -- every psm"]
        + ["--limit", "1", "--output-format", "json", "--output", str(out)],
    )
    assert result.exit_code == 0, result.output
    assert len(json.loads(out.read_text())) == 1


def test_query_parquet_writes_the_types_parquet_lacks_as_pandas_did(tmp_path):
    """A fixed-size array with a null is a list, a UHUGEINT and a HUGEINT sum keep their digits, an INTERVAL column is a
    duration of 30-day months, past the 292 years of Arrow's nanoseconds too, and a UNION of one member is that member,
    a map as well."""
    sql = (
        "SELECT *, (SELECT sum(x) FROM (VALUES (9007199254740992::BIGINT), (1)) t(x)) AS total, "
        "union_value(m := map(['one'], [1])) AS um, to_seconds(10000000000) AS long, "
        "INTERVAL '3000000 hours' - INTERVAL '125000 days' AS zero FROM (VALUES "
        "([1, 2]::BIGINT[2], 5::UHUGEINT, INTERVAL '1 month 2 days', union_value(i := 7::BIGINT)), (NULL, NULL, NULL, NULL)) "
        "t(ids, u, span, un)"
    )
    table = _query(tmp_path, sql, "parquet")
    assert table.schema.field("ids").type == pa.list_(pa.int64())
    assert table.schema.field("span").type == pa.duration("us")
    assert table.schema.field("um").type == pa.map_(pa.string(), pa.int32())
    assert table.column("long").cast(pa.int64()).to_pylist() == [10**16, 10**16]
    constant = {"total": 2**53 + 1, "um": [("one", 1)], "long": timedelta(seconds=10**10), "zero": timedelta(0)}
    assert table.to_pylist() == [
        {"ids": [1, 2], "u": 5, "span": timedelta(days=32), "un": 7, **constant},
        {"ids": None, "u": None, "span": None, "un": None, **constant},
    ]


def test_query_parquet_writes_bignums_as_decimals_and_bits_as_text(tmp_path):
    """A BIGNUM of up to 38 digits is a DECIMAL(38, 0), in a list, struct or union too, and a BIT its 0s and 1s, where
    Arrow took either as bytes."""
    sql = (
        "SELECT repeat('9', 38)::BIGNUM AS b, [('-' || repeat('9', 38))::BIGNUM, NULL] AS l, {'f': 5::BIGNUM} AS s, "
        "union_value(u := 7::BIGNUM) AS u, '00101'::BIT AS bit"
    )
    table = _query(tmp_path, sql, "parquet")
    assert table.schema.field("b").type == pa.decimal128(38, 0)
    assert table.schema.field("bit").type == pa.string()
    nines = "9" * 38
    assert table.to_pylist() == [
        {"b": Decimal(nines), "l": [Decimal(f"-{nines}"), None], "s": {"f": Decimal(5)}, "u": Decimal(7), "bit": "00101"}
    ]


@pytest.mark.parametrize(
    "value",
    ["repeat('9', 39)::BIGNUM", "ROW(340282366920938463463374607431768211455::UHUGEINT)"],
    ids=["bignum", "uhugeint-in-a-row"],
)
def test_query_parquet_stops_on_a_number_of_more_than_38_digits(tmp_path, value):
    """A BIGNUM or UHUGEINT of 39 digits, in a ROW() too, does not fit DECIMAL(38, 0), where Arrow wrote the UHUGEINT
    of a ROW() back as -1; on DuckDB 1.5, where a ROW() has unnamed fields, it is not cast."""
    result = _query(tmp_path, f"SELECT {value} AS v", "parquet")
    if value.startswith("ROW") and duckdb.sql("SELECT ROW(1) AS r").types[0].id != "tuple":
        assert "of column v; cast it" in result.output
    else:
        assert "to DECIMAL(38,0)" in str(result.exception)


def test_query_writes_a_row_of_unnamed_fields(tmp_path):
    """A ROW() keeps the nanoseconds of its fields and writes a BIT and BIGNUM in it to Parquet where SQL names its
    type, a TUPLE on DuckDB 2.0; a struct of unnamed fields, which it is on DuckDB 1.5, stays as it was in JSON, beside
    a named field too, and stops Parquet output."""
    named = duckdb.sql("SELECT ROW(1) AS r").types[0].id == "tuple"
    seconds = "01:02:03.123456789" if named else "01:02:03.123456"
    for folder in ("json", "parquet"):
        (tmp_path / folder).mkdir()
    sql = "SELECT ROW(TIME_NS '01:02:03.123456789', 2) AS r, {'t': TIME_NS '01:02:03.123456789', 'r': ROW(1, 2)} AS s"
    assert _query_json(tmp_path / "json", sql) == [{"r": [seconds, 2], "s": {"t": seconds, "r": [1, 2]}}]
    written = _query(tmp_path / "parquet", "SELECT ROW('101'::BIT, 5::BIGNUM) AS r", "parquet")
    if named:
        assert written.to_pylist() == [{"r": {"element1": "101", "element2": Decimal(5)}}]
    else:
        assert "of column r; cast it" in written.output


@pytest.mark.parametrize(
    "value",
    [
        "{'t': TIMETZ '10:00:00+03'}",
        "[INTERVAL 1 DAY]",
        "{'u': union_value(i := 1)}",
        "union_value(x := 1)::UNION(x INTEGER, s VARCHAR)",
    ],
    ids=["timetz", "nested-interval", "nested-union", "union-of-two-members"],
)
def test_query_parquet_stops_on_a_type_it_cannot_write(tmp_path, value):
    """Arrow drops the offset of a TIME WITH TIME ZONE; an INTERVAL or UNION inside another type, or a UNION of
    several members, has no Parquet type."""
    result = _query(tmp_path, f"SELECT {value} AS v", "parquet")
    assert result.exit_code != 0
    assert "of column v; cast it" in result.output


def test_query_parquet_stops_on_an_integer_of_more_than_38_digits_in_a_union(tmp_path):
    """Through Arrow the largest UHUGEINT comes back as -1; cast to DECIMAL(38, 0) it fails instead."""
    result = _query(tmp_path, "SELECT union_value(x := 340282366920938463463374607431768211455::UHUGEINT) AS v", "parquet")
    assert result.exit_code != 0
    assert "DECIMAL(38,0)" in str(result.exception)


@pytest.mark.parametrize("fmt", ["csv", "parquet"])
def test_query_csv_and_parquet_run_the_statements_once(tmp_path, fmt):
    """The statements before the query run once: the INSERT adds one row, not two, also when the sum, a HUGEINT,
    has the result projected, its repeated name numbered."""
    sql = "CREATE TABLE t (i INTEGER); INSERT INTO t VALUES (42); SELECT count(*) AS n, sum(i) AS N FROM t"
    output = _query(tmp_path, sql, fmt)
    assert (output.to_pylist() if fmt == "parquet" else output) == (
        [{"n": 1, "N_1": 42}] if fmt == "parquet" else "n,N_1\n1,42\n"
    )


def test_query_numbers_repeated_names_in_any_ascii_case_as_duckdb_does():
    from qpx.core.convert import unique_names

    assert unique_names(["a", "A", "a_1"]) == ["a", "A_1", "a_1_1"]


@pytest.mark.parametrize("fmt", ["json", "parquet", "csv"])
def test_query_numbers_the_repeated_column_names_of_a_join(tmp_path, fmt):
    """Two views' run_file_name in one result keep both values, under run_file_name and run_file_name_1."""
    dataset = tmp_path / "ds"
    dataset.mkdir()
    pq.write_table(
        pa.table({"psm_id": [1], "run_file_name": ["run_a"], "feature_id": pa.array([None], pa.int64())}),
        dataset / "x.psm.parquet",
    )
    out = tmp_path / f"out.{fmt}"
    sql = "SELECT p.run_file_name, f.run_file_name FROM psm p LEFT JOIN (SELECT NULL::BIGINT AS feature_id, NULL AS run_file_name) f USING (feature_id)"
    result = CliRunner().invoke(
        qpx_main, ["query", "sql", "--dataset", str(dataset), "--sql", sql, "--output-format", fmt, "--output", str(out)]
    )
    assert result.exit_code == 0, result.output
    if fmt == "csv":
        assert out.read_text().splitlines() == ["run_file_name,run_file_name_1", "run_a,"]
    else:
        rows = json.loads(out.read_text()) if fmt == "json" else pq.read_table(out).to_pylist()
        assert rows == [{"run_file_name": "run_a", "run_file_name_1": None}]


@pytest.mark.parametrize(
    "command",
    [
        ["convert", "mz", "--mzml-dir", "{tmp}", "-o", "{tmp}/a.mz.parquet"],
        ["pdc2qpx", "-a", "PDC000001", "--download-dir", "{tmp}/download", "--output-folder", "{tmp}/out", "--skip-download"],
    ],
)
def test_ms_levels_are_integers(tmp_path, command):
    args = [arg.format(tmp=tmp_path) for arg in command]
    result = CliRunner().invoke(qpx_main, args + ["--ms-levels", "MS2"])
    assert result.exit_code == 2
    assert "comma-separated integers" in result.output


def test_cdap_pg_needs_the_feature_view(tmp_path):
    """The pg view is aggregated from the feature file: asked for alone, without one, nothing is written."""
    psm_dir = tmp_path / "PDC000001"
    psm_dir.mkdir()
    out = tmp_path / "out"
    result = CliRunner().invoke(
        qpx_main, ["convert", "cdap", "--psm-dir", str(psm_dir), "--output-folder", str(out), "--view", "pg"]
    )
    assert result.exit_code == 1
    assert "request the feature view too" in result.output
    assert not list(out.glob("*.parquet"))


def _commands(group, path=()):
    for name in group.list_commands(None):
        command = group.get_command(None, name)
        if hasattr(command, "list_commands"):
            yield from _commands(command, (*path, name))
        else:
            yield " ".join((*path, name)), command


@pytest.mark.parametrize("name, command", list(_commands(qpx_main)), ids=lambda value: value if isinstance(value, str) else "")
def test_help_keeps_each_example_on_its_own_line(name, command):
    """Click rewraps a help paragraph unless it starts with the \\b control character."""
    runner_result = CliRunner().invoke(qpx_main, [*name.split(), "--help"])
    description = runner_result.output.split("Options:")[0]
    assert "\\b" not in description
    assert not re.search(r"\\ +--", description)


class TestRenamedOptions:
    """Old spellings of renamed options still parse until the next release, with a warning."""

    @staticmethod
    def _commands(command):
        yield command
        for sub in getattr(command, "commands", {}).values():
            yield from TestRenamedOptions._commands(sub)

    def test_every_old_spelling_names_an_option_of_its_command(self):
        renamed = [
            (command, old, new)
            for command in self._commands(qpx_main)
            for old, new in getattr(command, "renamed", {}).items()
            if new is not None
        ]
        assert renamed
        for command, old, new in renamed:
            names = {name for param in command.params for name in param.opts}
            assert new in names and old not in names, (command.name, old, new)

    def test_old_spellings_become_the_new_options(self):
        from qpx.cli.renamed import DATASET_PATH, _new_spellings

        renamed = {**DATASET_PATH, "--structures": "--view", "--compression": None}
        args = ["--structures", "psm, pg", "--dataset-path=d", "--compression", "zstd", "-n", "1", "--", "--structures"]
        assert _new_spellings(args, renamed) == ["--view", "psm", "--view", "pg", "--dataset=d", "-n", "1", "--", "--structures"]

    def test_an_old_option_without_a_value_leaves_the_next_option(self):
        result = CliRunner().invoke(qpx_main, ["convert", "--compression", "--help"])
        assert result.exit_code == 0, result.output
        assert "Usage:" in result.output

    def test_an_old_spelling_runs_the_command_with_a_warning(self):
        old = CliRunner().invoke(qpx_main, ["info", "schema", "--canonical", "--structure", "psm"])
        new = CliRunner().invoke(qpx_main, ["info", "schema", "--canonical", "--view", "psm"])
        assert old.exit_code == new.exit_code == 0, old.output
        assert old.stdout == new.stdout
        assert "WARNING: --structure is deprecated and will be removed in the next release; use --view" in old.stderr

    def test_convert_ignores_the_removed_compression(self):
        result = CliRunner().invoke(qpx_main, ["convert", "sdrf", "--compression", "zstd", "--help"])
        _assert_help(result, "--sdrf-file")
        assert "WARNING: --compression is deprecated and ignored" in result.stderr


def test_exiting_empties_the_caches_of_functions_and_static_methods():
    """The caches emptied as qpxc exits include a static method's, which its class holds."""
    parse_protein_text = vars(CdapBaseAdapter)["_parse_protein_text"].__func__
    parse_protein_text("P12345")
    _from_proforma_cached("PEPTIDE", "PEPTIDE")
    _empty_caches()
    assert parse_protein_text.cache_info().currsize == 0
    assert _from_proforma_cached.cache_info().currsize == 0
