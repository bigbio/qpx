"""Spectronaut converter integration tests using small example dataset.

Runs the full Spectronaut conversion pipeline once (module scope) and
validates that feature.parquet, pg.parquet, and ontology.parquet are
written with correct schemas and plausible values.
"""

from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import pytest

from tests.conftest import assert_pg_table_wellformed, read_view_table

EXAMPLES_DIR = Path(__file__).resolve().parent.parent / "examples" / "spectronaut" / "small"

_REPORT = EXAMPLES_DIR / "spectronaut_report.tsv"


# ---------------------------------------------------------------------------
# Module-scoped fixture: run conversion once, share outputs across tests
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def converted_output(tmp_path_factory):
    """Run Spectronaut conversion once for all tests in this module."""
    from qpx.converters.spectronaut.converter import SpectronautConverter

    if not _REPORT.exists():
        pytest.skip(f"Test data not found: {_REPORT}")

    output = tmp_path_factory.mktemp("spectronaut_output")

    converter = SpectronautConverter(report_path=str(_REPORT))
    converter.convert_features(
        qvalue_threshold=1.0,
        output_folder=str(output),
        output_prefix="sn_test",
    )
    converter.convert_pg(
        output_folder=str(output),
        output_prefix="sn_test",
    )
    converter.write_ontology(output_folder=output, prefix="sn_test")
    converter.write_provenance(output_folder=output, prefix="sn_test")
    converter.write_dataset(output_folder=output, prefix="sn_test")

    return output


@pytest.fixture(scope="module")
def feature_table(converted_output):
    """Read the feature.parquet produced by the converter."""
    path = converted_output / "sn_test.feature.parquet"
    assert path.exists(), "feature.parquet was not produced"
    return read_view_table(str(path))


@pytest.fixture(scope="module")
def pg_table(converted_output):
    """Read the pg.parquet produced by the converter."""
    path = converted_output / "sn_test.pg.parquet"
    assert path.exists(), "pg.parquet was not produced"
    return read_view_table(str(path))


# ---------------------------------------------------------------------------
# Feature conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestSpectronautFeatureConversion:
    """Validate feature.parquet output from Spectronaut conversion."""

    def test_file_exists(self, converted_output):
        path = converted_output / "sn_test.feature.parquet"
        assert path.exists(), "feature.parquet was not created"

    def test_has_rows(self, feature_table):
        assert feature_table.num_rows > 0, "feature.parquet is empty"

    def test_sequence_values_are_nonempty(self, feature_table):
        sequences = feature_table.column("sequence").to_pylist()
        for seq in sequences:
            assert isinstance(seq, str) and len(seq) > 0

    def test_group_unique_only_for_proteotypic_peptides(self, feature_table):
        """The report does not list a peptide's proteins: only a proteotypic one is known to be group-unique."""
        pairs = set(zip(feature_table.column("unique").to_pylist(), feature_table.column("is_group_unique").to_pylist()))
        assert pairs == {(True, True), (False, None)}

    def test_charge_values_are_valid(self, feature_table):
        charges = feature_table.column("charge").to_pylist()
        for charge in charges:
            assert 1 <= charge <= 10, f"Charge out of range: {charge}"

    def test_intensities_are_nonnegative(self, feature_table):
        rows = feature_table.column("intensities").to_pylist()
        for row_intensities in rows:
            assert row_intensities is not None and len(row_intensities) > 0
            for entry in row_intensities:
                assert entry["intensity"] >= 0, f"Negative intensity: {entry['intensity']}"

    def test_run_file_names_are_nonempty(self, feature_table):
        run_names = feature_table.column("run_file_name").to_pylist()
        for name in run_names:
            assert isinstance(name, str) and len(name) > 0

    def test_two_runs_present(self, feature_table):
        run_names = set(feature_table.column("run_file_name").to_pylist())
        assert len(run_names) == 2, f"Expected 2 runs, got {len(run_names)}"

    def test_scan_is_empty_list(self, feature_table):
        scans = feature_table.column("scan").to_pylist()
        for scan in scans:
            assert scan == [], f"Expected empty scan list, got {scan}"

    def test_qvalues_with_a_column_are_not_also_scores(self, feature_table):
        """EG.Qvalue and PG.Qvalue are only precursor_qvalue and pg_global_qvalue (#377)."""
        names = {
            score["score_name"] for scores in feature_table.column("additional_scores").to_pylist() for score in scores or []
        }
        assert names.isdisjoint({"qvalue", "precursor_qvalue", "pg_qvalue"})
        assert feature_table.column("precursor_qvalue").null_count == 0
        assert feature_table.column("pg_global_qvalue").null_count == 0

    def test_schema_validation(self, feature_table):
        from qpx.core.data import FeatureSchema

        errors = FeatureSchema.validate(feature_table)
        assert not errors, f"Schema validation errors: {errors}"


# ---------------------------------------------------------------------------
# Protein group conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestSpectronautPgConversion:
    """Validate pg.parquet output from Spectronaut conversion."""

    def test_file_exists(self, converted_output):
        path = converted_output / "sn_test.pg.parquet"
        assert path.exists(), "pg.parquet was not created"

    def test_has_rows(self, pg_table):
        assert pg_table.num_rows > 0, "pg.parquet is empty"

    def test_pg_table_wellformed(self, pg_table):
        """grouped_runs, pg_accessions, anchor_protein, intensities are all well-formed."""
        assert_pg_table_wellformed(pg_table)

    def test_qvalues_are_only_columns(self, pg_table):
        """PG.Qvalue and PG.QValue (Run-Wise) are only global_qvalue and pg_qvalue (#377)."""
        assert pg_table.column("additional_scores").null_count == pg_table.num_rows
        assert pg_table.column("global_qvalue").null_count == 0
        assert pg_table.column("pg_qvalue").null_count == 0

    def test_schema_validation(self, pg_table):
        from qpx.core.data import PgSchema

        errors = PgSchema.validate(pg_table)
        assert not errors, f"Schema validation errors: {errors}"


# ---------------------------------------------------------------------------
# Ontology conversion tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestSpectronautOntologyConversion:
    """Validate ontology.parquet output from Spectronaut conversion."""

    def test_ontology_file_exists_or_no_scores(self, converted_output):
        path = converted_output / "sn_test.ontology.parquet"
        assert path.exists(), "ontology.parquet not written (no scores discovered)"
        table = pq.read_table(str(path))
        assert table.num_rows > 0, "ontology.parquet exists but is empty"

    def test_ontology_columns(self, converted_output):
        path = converted_output / "sn_test.ontology.parquet"
        assert path.exists(), "ontology.parquet not written (no scores discovered)"
        table = pq.read_table(str(path))
        column_names = set(table.column_names)
        expected = {"field_name", "view"}
        missing = expected - column_names
        assert not missing, f"Missing ontology columns: {missing}"

    def test_qvalue_columns_name_their_source(self, converted_output):
        """Each q-value column has a row naming its Spectronaut column, and the old score names have none (#377)."""
        table = pq.read_table(str(converted_output / "sn_test.ontology.parquet"))
        rows = {(row["view"], row["field_name"]): (row["source_column_name"], row["source_tool"]) for row in table.to_pylist()}
        expected = {
            ("feature", "precursor_qvalue"): ("EG.Qvalue", "Spectronaut"),
            ("feature", "pg_global_qvalue"): ("PG.Qvalue", "Spectronaut"),
            ("pg", "global_qvalue"): ("PG.Qvalue", "Spectronaut"),
            ("pg", "pg_qvalue"): ("PG.QValue (Run-Wise)", "Spectronaut"),
        }
        assert {key: rows.get(key) for key in expected} == expected
        assert ("feature", "qvalue") not in rows
        assert ("feature", "pg_qvalue") not in rows

    def test_schema_validation(self, converted_output):
        from qpx.core.data import OntologySchema

        path = converted_output / "sn_test.ontology.parquet"
        assert path.exists(), "ontology.parquet not written (no scores discovered)"
        table = pq.read_table(str(path))
        errors = OntologySchema.validate(table)
        assert not errors, f"Schema validation errors: {errors}"


# ---------------------------------------------------------------------------
# Provenance tests
# ---------------------------------------------------------------------------


@pytest.mark.integration
class TestSpectronautProvenance:
    """Validate provenance.parquet output."""

    def test_provenance_exists(self, converted_output):
        path = converted_output / "sn_test.provenance.parquet"
        assert path.exists(), "provenance.parquet was not created"

    def test_has_spectronaut_step(self, converted_output):
        path = converted_output / "sn_test.provenance.parquet"
        assert path.exists(), "provenance.parquet not written"
        table = pq.read_table(str(path))
        tool_names = table.column("tool_name").to_pylist()
        assert any("Spectronaut" in str(t) for t in tool_names if t), "Expected Spectronaut in provenance tool_names"

    def test_has_qpx_step(self, converted_output):
        path = converted_output / "sn_test.provenance.parquet"
        assert path.exists(), "provenance.parquet not written"
        table = pq.read_table(str(path))
        tool_names = table.column("tool_name").to_pylist()
        assert any("qpx" in str(t).lower() for t in tool_names if t), "Expected qpx in provenance tool_names"


class TestRunNameNormalization:
    """Regression for bigbio/qpx#252: the Spectronaut feature adapter stripped
    only ``\\.(mzML|raw|d)$`` case-sensitively while the pg adapter stripped
    ``(?i)\\.(mzML|raw|d|wiff|htrms)$``, so ``.wiff`` / ``.htrms`` / ``.RAW``
    broke feature<->pg<->run joins. Both adapters must strip the same set,
    case-insensitively, by DuckDB SQL."""

    @staticmethod
    def _run_expr(part: str) -> str:
        # part looks like "run_name(...) AS <alias>"; return the expression.
        return part.rsplit(" AS ", 1)[0]

    def test_feature_and_pg_use_same_extension_strip(self):
        from qpx.converters.spectronaut.feature_adapter import SpectronautFeatureAdapter as FeatureAdapter
        from qpx.converters.spectronaut.pg_adapter import SpectronautPgAdapter as PgAdapter

        r = {
            "sequence": "SEQ",
            "charge": "CHG",
            "run_file_name": "RUN",
            "pg_accessions": "PG",
            "intensity": "INT",
        }
        core = FeatureAdapter._build_core_select_parts(r, set())
        with FeatureAdapter() as adapter:
            meta = adapter._build_identification_select_parts(r, set())
        pg = PgAdapter._build_pg_select_parts(r, set())

        feat_run = next(self._run_expr(p) for p in core if p.endswith("AS run_file_name"))
        feat_id_run = next(self._run_expr(p) for p in meta if p.endswith("AS id_run_file_name"))
        pg_run = next(self._run_expr(p) for p in pg if p.endswith("AS run_file_name"))

        with FeatureAdapter() as adapter:
            adapter._define_run_name([], None)
            con = adapter._conn
            for name in ("sample.mzML", "sample.RAW", "sample.wiff", "sample.wiff2", "sample.HTRMS", "sample.d"):
                # Evaluate each adapter's expression against the same input value.
                feat_val = con.execute(f'SELECT {feat_run} FROM (SELECT ? AS "RUN") r', [name]).fetchone()[0]
                feat_id_val = con.execute(f'SELECT {feat_id_run} FROM (SELECT ? AS "RUN") r', [name]).fetchone()[0]
                pg_val = con.execute(f'SELECT {pg_run} FROM (SELECT ? AS "RUN") r', [name]).fetchone()[0]
                assert feat_val == "sample", f"feature did not strip {name}: {feat_val}"
                assert feat_id_val == "sample", f"feature id_run did not strip {name}: {feat_id_val}"
                assert pg_val == "sample", f"pg did not strip {name}: {pg_val}"
                assert feat_val == pg_val == feat_id_val


@pytest.mark.parametrize("comma", [False, True])
def test_ptm_localization_probabilities_become_scores_and_candidates(tmp_path, comma):
    """EG.PTMLocalizationProbabilities holds percentages, also with a decimal comma; EG.PTMAssayProbability is an additional
    score."""
    from qpx.converters.spectronaut.converter import SpectronautConverter

    report = pd.read_csv(_REPORT, sep="\t", nrows=1, low_memory=False)
    report["EG.ModifiedSequence"] = "_PVS[Phospho (STY)]PSK_"
    report["PEP.StrippedSequence"] = "PVSPSK"
    localization = "_PVS[Phospho (STY): 92.3%]PS[Phospho (STY): 7.7%]K_"
    report["EG.PTMLocalizationProbabilities"] = localization.replace(".", ",") if comma else localization
    report["EG.PTMAssayProbability"] = 0.95
    path = tmp_path / "report.tsv"
    report.to_csv(path, sep="\t", index=False)

    converter = SpectronautConverter(report_path=str(path))
    converter.convert_features(qvalue_threshold=1.0, output_folder=str(tmp_path), output_prefix="sn")
    feature = read_view_table(next(tmp_path.glob("sn*feature*.parquet"))).to_pylist()[0]

    assert [(c["position"], c["amino_acid"], c["probability"], c["assigned"], c["alternative_group"])
            for c in feature["modification_candidates"]] == [
        (3, "S", pytest.approx(0.923), True, 1),
        (5, "S", pytest.approx(0.077), False, 1),
    ]  # fmt: skip
    site_scores = feature["modifications"][0]["positions"][0]["scores"]
    assert site_scores[0]["score_name"] == "localization_probability"
    assert {s["score_name"] for s in feature["additional_scores"]} >= {"spectronaut_ptm_assay_probability"}


def test_localization_of_an_unlocalized_modification_is_skipped():
    from qpx.converters.spectronaut.constants import localization_sites

    assert localization_sites("_C[Carbamidomethyl (C)]PEK_", "CPEK") == {}
    assert localization_sites("_PS[Phospho (STY): 100%]K_", "OTHER") == {}


@pytest.mark.parametrize(("encoding", "gzipped"), [("utf-8", True), ("cp1252", False), ("cp1252", True)])
def test_gzipped_and_windows_1252_reports_convert_as_the_utf8_report(tmp_path, monkeypatch, encoding, gzipped):
    """A gzipped report, or one in Windows-1252 as Spectronaut 15 writes it, converts as the UTF-8 report does.

    The UTF-8 copy of a Windows-1252 report is removed, with the spill folder it created.
    """
    import gzip

    from qpx.converters.spectronaut.converter import SpectronautConverter

    monkeypatch.chdir(tmp_path)
    # An em dash, the byte 0x97 in Windows-1252, in every run name.
    text = _REPORT.read_text(encoding="utf-8").replace("_EV_TP_", "_EV—TP_")
    utf8 = tmp_path / "utf8.tsv"
    utf8.write_text(text, encoding="utf-8")
    other = tmp_path / ("other.tsv.gz" if gzipped else "other.tsv")
    with (gzip.open if gzipped else open)(other, "wt", encoding=encoding) as handle:
        handle.write(text)

    tables = []
    for report in (utf8, other):
        output = tmp_path / report.name.split(".")[0]
        output.mkdir()
        converter = SpectronautConverter(report_path=str(report))
        assert converter.available_views() == ["feature", "pg"]
        converter.convert_features(qvalue_threshold=1.0, output_folder=str(output), output_prefix="sn")
        converter.convert_pg(output_folder=str(output), output_prefix="sn")
        tables.append({view: pq.read_table(output / f"sn.{view}.parquet") for view in ("feature", "pg")})

    assert "_EV—TP_" in tables[0]["feature"].column("run_file_name")[0].as_py()
    for view in ("feature", "pg"):
        assert tables[1][view].equals(tables[0][view])
    assert not (tmp_path / ".tmp").exists()
